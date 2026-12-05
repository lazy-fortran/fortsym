module fortsym_limit_rules
    !! Limits that the rules of fortsym_limits do not decide alone. Every
    !! limit is moved to t -> +oo: x -> a from above is x = a + 1/t, from
    !! below x = a - 1/t, and x -> -oo is x = -t. A two-sided limit at a finite
    !! point is the common value of the one-sided limits. At +oo, after the
    !! direct rules:
    !!
    !! - f**g with g depending on t is exp(g*log(f)), and t > 0 refines abs,
    !!   sqrt and log of t;
    !! - exp, log, sqrt, atan, tanh and the other continuous functions take the
    !!   limit of their argument;
    !! - sums add the limits of their terms unless oo - oo appears, which is
    !!   brought over a common denominator;
    !! - products and quotients combine the limits of their factors, and 0/0,
    !!   oo/oo and 0*oo use l'Hopital's rule.
    !!
    !! The recursion is bounded by max_depth.
    use, intrinsic :: iso_fortran_env, only: int64, dp => real64
    use fortsym_arena, only: arena_t, NK_INT, NK_RAT, NK_ADD, NK_MUL, NK_POW, &
        NK_FUNC
    use fortsym_string, only: chars
    use fortsym_expr, only: expr_t, sym, num, exp, log, sin, cos, sqrt, oo_expr, &
        pi_expr, &
        operator(+), operator(-), operator(*), operator(/), operator(**), &
        operator(==)
    use fortsym_subs, only: subs
    use fortsym_diff, only: diff
    use fortsym_numeric, only: numeric_value
    use fortsym_assume, only: assumption_context_t, make_assumption_context, &
        with_assumption, positive
    use fortsym_poly, only: poly_together
    use fortsym_limits, only: limit_of, limit_value_t, limit_point_t, &
        plus_infinity, LIMIT_FINITE, LIMIT_PLUS_INF, LIMIT_MINUS_INF, &
        AT_FINITE, AT_PLUS_INF, AT_MINUS_INF, FROM_ABOVE, FROM_BELOW, TWO_SIDED
    use fortsym_engine, only: engine_result_t
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use fortsym_gruntz, only: gruntz_limit
    implicit none
    private

    public :: limit_by_rules

    integer, parameter :: max_depth = 8

    type :: state_t
        type(native_engine_t) :: plain, positive_t
        type(assumption_context_t) :: facts
        type(expr_t) :: t
    end type state_t

contains

    !> The limit of e as var approaches point from direction.
    function limit_by_rules(a, e, var, point, direction, ok, why) result(r)
        type(arena_t), target, intent(inout) :: a
        type(expr_t), intent(in) :: e, var
        type(limit_point_t), intent(in) :: point
        integer, intent(in) :: direction
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(limit_value_t) :: r, above, below
        type(state_t) :: st
        character(:), allocatable :: why_above, why_below
        logical :: ok_above, ok_below

        r = limit_of(a, e, var, point, direction, ok, why)
        if (ok) return
        st%t = sym(a, "t_limit_rules")
        st%plain = make_native_engine(a)
        st%facts = with_assumption(make_assumption_context(a), positive(st%t))
        st%positive_t = make_native_engine(a, st%facts)
        select case (point%at)
        case (AT_PLUS_INF)
            r = at_infinity(st, subs(e, var, st%t), 0, ok, why)
        case (AT_MINUS_INF)
            r = at_infinity(st, subs(e, var, -st%t), 0, ok, why)
        case default
            if (direction == FROM_ABOVE) then
                r = at_infinity(st, subs(e, var, point%value + 1/st%t), 0, ok, why)
            else if (direction == FROM_BELOW) then
                r = at_infinity(st, subs(e, var, point%value - 1/st%t), 0, ok, why)
            else
                above = at_infinity(st, subs(e, var, point%value + 1/st%t), 0, &
                    ok_above, why_above)
                below = at_infinity(st, subs(e, var, point%value - 1/st%t), 0, &
                    ok_below, why_below)
                ok = .false.
                r = above
                if (.not. ok_above) then
                    why = "limit from above: "//why_above
                else if (.not. ok_below) then
                    why = "limit from below: "//why_below
                else if (same_limit(st, above, below)) then
                    ok = .true.
                    why = ""
                else
                    why = "the one-sided limits differ"
                end if
            end if
        end select
    end function limit_by_rules

    recursive function at_infinity(st, f_in, depth, ok, why) result(r)
        type(state_t), intent(inout) :: st
        type(expr_t), intent(in) :: f_in
        integer, intent(in) :: depth
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(limit_value_t) :: r
        type(expr_t) :: f
        character(:), allocatable :: direct

        r = limit_of(f_in%a, f_in, st%t, plus_infinity(), TWO_SIDED, ok, why)
        if (ok) return
        direct = why
        ! Gruntz's algorithm decides every limit of an exp-log function; the
        ! rules below remain for what it refuses, such as bounded oscillation.
        if (depth == 0) then
            r = gruntz_limit(st%positive_t, f_in, st%t, ok, why)
            if (ok) return
        end if
        if (depth > max_depth) then
            why = "the rules recurse deeper than allowed"
            return
        end if
        f = refined(st, exp_form(st, f_in))
        if (.not. (f == f_in)) then
            r = limit_of(f%a, f, st%t, plus_infinity(), TWO_SIDED, ok, why)
            if (ok) return
        end if
        select case (f%kind())
        case (NK_FUNC)
            r = function_limit(st, f, depth, ok, why)
        case (NK_ADD)
            r = sum_limit(st, f, depth, ok, why)
        case (NK_MUL)
            r = product_limit(st, f, depth, ok, why)
        case (NK_POW)
            if (negative_number(f%arg(2))) then
                r = product_limit(st, f, depth, ok, why)
            else
                r = power_limit(st, f, depth, ok, why)
            end if
        case default
            ok = .false.
            why = direct
        end select
    end function at_infinity

    recursive function function_limit(st, f, depth, ok, why) result(r)
        type(state_t), intent(inout) :: st
        type(expr_t), intent(in) :: f
        integer, intent(in) :: depth
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(limit_value_t) :: r, inner
        character(:), allocatable :: name
        type(expr_t) :: value
        real(dp) :: v
        logical :: known

        ok = .false.
        name = chars(f%name())
        if (f%nargs() /= 1) then
            why = "function "//name//" of several arguments"
            return
        end if
        inner = at_infinity(st, f%arg(1), depth + 1, ok, why)
        if (.not. ok) return
        ok = .false.
        r%kind = LIMIT_FINITE
        if (inner%kind == LIMIT_FINITE) then
            if (name == "log") then
                call numeric_value(inner%value, v, known, why)
                if (known .and. v == 0) then
                    ! log of something that tends to zero; t > 0 makes
                    ! the arguments built here positive.
                    r%kind = LIMIT_MINUS_INF
                    ok = .true.
                    why = ""
                    return
                end if
                if (.not. known .or. v < 0) then
                    why = "log of a limit that is not known to be positive"
                    return
                end if
            end if
            value = f
            value%id = f%a%func(name, [inner%value%id])
            r%value = simplified(st, value)
            ok = .true.
            why = ""
            return
        end if
        select case (name)
        case ("exp")
            if (inner%kind == LIMIT_PLUS_INF) then
                r%kind = LIMIT_PLUS_INF
            else
                r%value = num(f%a, 0)
            end if
        case ("log", "sqrt", "sinh", "asinh", "acosh")
            if (inner%kind /= LIMIT_PLUS_INF .and. name /= "sinh" .and. &
                name /= "asinh") then
                why = name//" of a limit -oo"
                return
            end if
            r%kind = inner%kind
        case ("cosh", "abs")
            r%kind = LIMIT_PLUS_INF
        case ("atan")
            r%value = pi_expr(f%a)/2
            if (inner%kind == LIMIT_MINUS_INF) r%value = -pi_expr(f%a)/2
        case ("tanh", "erf")
            r%value = num(f%a, 1)
            if (inner%kind == LIMIT_MINUS_INF) r%value = num(f%a, -1)
        case default
            why = name//" has no limit at an infinite argument"
            return
        end select
        ok = .true.
        why = ""
    end function function_limit

    !> b**c with c free of t and not a negative number.
    recursive function power_limit(st, f, depth, ok, why) result(r)
        type(state_t), intent(inout) :: st
        type(expr_t), intent(in) :: f
        integer, intent(in) :: depth
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(limit_value_t) :: r, base
        real(dp) :: v
        logical :: known

        if (depends(f%arg(2), st%t)) then
            ok = .false.
            why = "a power whose exponent depends on the variable"
            return
        end if
        base = at_infinity(st, f%arg(1), depth + 1, ok, why)
        if (.not. ok) return
        if (base%kind == LIMIT_FINITE) then
            r%kind = LIMIT_FINITE
            r%value = simplified(st, base%value**f%arg(2))
            return
        end if
        call numeric_value(f%arg(2), v, known, why)
        ok = known .and. v > 0 .and. base%kind == LIMIT_PLUS_INF
        if (.not. ok) then
            why = "a power of an infinite base with an exponent of unknown sign"
            return
        end if
        why = ""
        r%kind = LIMIT_PLUS_INF
    end function power_limit

    recursive function sum_limit(st, f, depth, ok, why) result(r)
        type(state_t), intent(inout) :: st
        type(expr_t), intent(in) :: f
        integer, intent(in) :: depth
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(limit_value_t) :: r, term
        type(expr_t) :: finite, together, top_part, bottom_part
        logical :: plus, minus, good
        integer :: k

        plus = .false.
        minus = .false.
        finite = num(f%a, 0)
        do k = 1, f%nargs()
            term = at_infinity(st, f%arg(k), depth + 1, ok, why)
            if (.not. ok) return
            select case (term%kind)
            case (LIMIT_PLUS_INF)
                plus = .true.
            case (LIMIT_MINUS_INF)
                minus = .true.
            case default
                finite = finite + term%value
            end select
        end do
        if (plus .and. minus) then
            ! oo - oo: one quotient over a common denominator.
            call poly_together(f%a, f, together, good, why)
            ok = .false.
            if (.not. good .or. together == f) then
                if (conjugate_form(f, together)) then
                    call split_fraction(together, top_part, bottom_part, good)
                    top_part = simplified(st, expanded_square(st, top_part))
                    r = at_infinity(st, top_part/bottom_part, depth + 1, ok, why)
                    return
                end if
                why = "oo - oo that no common denominator resolves"
                return
            end if
            r = at_infinity(st, together, depth + 1, ok, why)
            return
        end if
        ok = .true.
        why = ""
        if (plus) then
            r%kind = LIMIT_PLUS_INF
        else if (minus) then
            r%kind = LIMIT_MINUS_INF
        else
            r%kind = LIMIT_FINITE
            r%value = simplified(st, finite)
        end if
    end function sum_limit

    !> Splits f into a numerator and a denominator by the sign of each
    !> factor's exponent and combines their limits, with l'Hopital's rule for
    !> 0/0 and oo/oo, and 0*oo written as a quotient.
    recursive function product_limit(st, f, depth, ok, why) result(r)
        type(state_t), intent(inout) :: st
        type(expr_t), intent(in) :: f
        integer, intent(in) :: depth
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(limit_value_t) :: r, top, bottom, factor
        type(expr_t) :: numerator, denominator, piece, zeros, infinities, rest
        integer :: k, n, n_zero, n_inf
        logical :: has_den

        call split_fraction(f, numerator, denominator, has_den)
        if (has_den) then
            top = at_infinity(st, numerator, depth + 1, ok, why)
            if (.not. ok) return
            bottom = at_infinity(st, denominator, depth + 1, ok, why)
            if (.not. ok) return
            r = quotient(st, numerator, denominator, top, bottom, depth, ok, why)
            return
        end if
        ! A product without a denominator: 0*oo becomes zeros/(1/infinities).
        n = 1
        if (f%kind() == NK_MUL) n = f%nargs()
        zeros = num(f%a, 1)
        infinities = num(f%a, 1)
        rest = num(f%a, 1)
        n_zero = 0
        n_inf = 0
        do k = 1, n
            piece = f
            if (f%kind() == NK_MUL) piece = f%arg(k)
            factor = at_infinity(st, piece, depth + 1, ok, why)
            if (.not. ok) return
            if (factor%kind /= LIMIT_FINITE) then
                infinities = infinities*piece
                n_inf = n_inf + 1
            else if (is_zero(st, factor%value)) then
                zeros = zeros*piece
                n_zero = n_zero + 1
            else
                rest = rest*piece
            end if
        end do
        if (n == 1) then
            ok = .false.
            why = "no rule for a single factor"
            return
        end if
        if (n_zero > 0 .and. n_inf > 0) then
            ! zeros/(1/infinities) is 0/0. The operators would fold it back
            ! into the product, so l'Hopital's rule is applied to the pair.
            top%kind = LIMIT_FINITE
            top%value = num(f%a, 0)
            bottom = top
            r = quotient(st, rest*zeros, 1/infinities, top, bottom, depth, ok, why)
            return
        end if
        r = combine_product(st, f, depth, ok, why)
    end function product_limit

    recursive function combine_product(st, f, depth, ok, why) result(r)
        type(state_t), intent(inout) :: st
        type(expr_t), intent(in) :: f
        integer, intent(in) :: depth
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(limit_value_t) :: r, factor
        type(expr_t) :: finite
        integer :: k, sign
        logical :: infinite
        real(dp) :: v
        logical :: known

        finite = num(f%a, 1)
        sign = 1
        infinite = .false.
        do k = 1, f%nargs()
            factor = at_infinity(st, f%arg(k), depth + 1, ok, why)
            if (.not. ok) return
            if (factor%kind == LIMIT_FINITE) then
                finite = finite*factor%value
            else
                infinite = .true.
                if (factor%kind == LIMIT_MINUS_INF) sign = -sign
            end if
        end do
        finite = simplified(st, finite)
        ok = .true.
        why = ""
        r%kind = LIMIT_FINITE
        r%value = finite
        if (.not. infinite) return
        call numeric_value(finite, v, known, why)
        if (.not. known .or. v == 0) then
            ok = .false.
            why = "an infinite factor times a factor of unknown sign"
            return
        end if
        why = ""
        if (v < 0) sign = -sign
        r%kind = LIMIT_PLUS_INF
        if (sign < 0) r%kind = LIMIT_MINUS_INF
    end function combine_product

    recursive function quotient(st, numerator, denominator, top, bottom, depth, &
            ok, why) result(r)
        type(state_t), intent(inout) :: st
        type(expr_t), intent(in) :: numerator, denominator
        type(limit_value_t), intent(in) :: top, bottom
        integer, intent(in) :: depth
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(limit_value_t) :: r
        logical :: top_zero, bottom_zero, known
        real(dp) :: v
        integer :: sign

        ok = .true.
        why = ""
        r%kind = LIMIT_FINITE
        top_zero = .false.
        bottom_zero = .false.
        if (top%kind == LIMIT_FINITE) top_zero = is_zero(st, top%value)
        if (bottom%kind == LIMIT_FINITE) bottom_zero = is_zero(st, bottom%value)
        if ((top_zero .and. bottom_zero) .or. &
            (top%kind /= LIMIT_FINITE .and. bottom%kind /= LIMIT_FINITE)) then
            ! l'Hopital's rule
            r = at_infinity(st, simplified(st, diff(numerator, st%t)/ &
                diff(denominator, st%t)), depth + 1, ok, why)
            return
        end if
        if (top%kind == LIMIT_FINITE .and. bottom%kind == LIMIT_FINITE) then
            if (bottom_zero) then
                call numeric_value(top%value, v, known, why)
                if (known .and. v /= 0) &
                    call sign_near_infinity(st, denominator, depth, sign, known)
                if (.not. known .or. v == 0) then
                    ok = .false.
                    why = "a nonzero numerator over a denominator that tends to "// &
                        "zero with an unknown sign"
                    return
                end if
                why = ""
                r%kind = LIMIT_PLUS_INF
                if (sign*v < 0) r%kind = LIMIT_MINUS_INF
                return
            end if
            r%value = simplified(st, top%value/bottom%value)
            return
        end if
        if (top%kind == LIMIT_FINITE) then
            r%value = num(numerator%a, 0)
            return
        end if
        ! oo over a finite nonzero limit
        call numeric_value(bottom%value, v, known, why)
        if (.not. known .or. v == 0) then
            ok = .false.
            why = "oo over a limit of unknown sign"
            return
        end if
        why = ""
        r%kind = top%kind
        if (v < 0) then
            if (top%kind == LIMIT_PLUS_INF) then
                r%kind = LIMIT_MINUS_INF
            else
                r%kind = LIMIT_PLUS_INF
            end if
        end if
    end function quotient

    !> The sign of g for large t when g tends to zero: the sign of the first
    !> nonzero limit of g*t**k, k = 1, ..., 4.
    recursive subroutine sign_near_infinity(st, g, depth, sign, known)
        type(state_t), intent(inout) :: st
        type(expr_t), intent(in) :: g
        integer, intent(in) :: depth
        integer, intent(out) :: sign
        logical, intent(out) :: known
        type(limit_value_t) :: scaled
        character(:), allocatable :: why
        real(dp) :: v
        logical :: good
        integer :: k

        sign = 0
        known = .false.
        do k = 1, 4
            scaled = at_infinity(st, g*st%t**k, depth + 1, good, why)
            if (.not. good) return
            select case (scaled%kind)
            case (LIMIT_PLUS_INF)
                sign = 1
            case (LIMIT_MINUS_INF)
                sign = -1
            case default
                call numeric_value(scaled%value, v, good, why)
                if (.not. good) return
                if (v > 0) sign = 1
                if (v < 0) sign = -1
            end select
            if (sign /= 0) then
                known = .true.
                return
            end if
        end do
    end subroutine sign_near_infinity

    !> u + v = (u**2 - v**2)/(u - v) for two terms, one of them c*sqrt(w).
    logical function conjugate_form(f, out) result(found)
        type(expr_t), intent(in) :: f
        type(expr_t), intent(out) :: out
        type(expr_t) :: u, v
        found = .false.
        out = f
        if (f%kind() /= NK_ADD .or. f%nargs() /= 2) return
        u = f%arg(1)
        v = f%arg(2)
        if (.not. (has_square_root(u) .or. has_square_root(v))) return
        out = (u**2 - v**2)/(u - v)
        found = .true.
    end function conjugate_form

    logical function has_square_root(e) result(yes)
        type(expr_t), intent(in) :: e
        type(expr_t) :: piece
        integer :: k, n
        yes = .false.
        n = 1
        if (e%kind() == NK_MUL) n = e%nargs()
        do k = 1, n
            piece = e
            if (e%kind() == NK_MUL) piece = e%arg(k)
            if (piece%kind() == NK_POW) then
                if (piece%arg(2) == num(e%a, 1)/2) yes = .true.
            else if (piece%kind() == NK_FUNC) then
                if (chars(piece%name()) == "sqrt") yes = .true.
            end if
        end do
    end function has_square_root

    !> f = numerator/denominator with the factors whose exponent is a negative
    !> number in the denominator.
    subroutine split_fraction(f, numerator, denominator, has_den)
        type(expr_t), intent(in) :: f
        type(expr_t), intent(out) :: numerator, denominator
        logical, intent(out) :: has_den
        type(expr_t) :: piece, exponent
        integer :: k, n

        numerator = num(f%a, 1)
        denominator = num(f%a, 1)
        has_den = .false.
        n = 1
        if (f%kind() == NK_MUL) n = f%nargs()
        do k = 1, n
            piece = f
            if (f%kind() == NK_MUL) piece = f%arg(k)
            if (piece%kind() == NK_POW) then
                exponent = piece%arg(2)
                if (negative_number(exponent)) then
                    denominator = denominator*piece%arg(1)**(-exponent)
                    has_den = .true.
                    cycle
                end if
            end if
            numerator = numerator*piece
        end do
    end subroutine split_fraction

    !> f with every power whose exponent depends on t written as exp(g*log(f)).
    recursive function exp_form(st, e) result(out)
        type(state_t), intent(inout) :: st
        type(expr_t), intent(in) :: e
        type(expr_t) :: out, base, exponent, child
        integer, allocatable :: children(:)
        integer :: k

        out = e
        if (e%nargs() == 0) return
        if (e%kind() == NK_POW) then
            base = exp_form(st, e%arg(1))
            exponent = exp_form(st, e%arg(2))
            if (depends(exponent, st%t)) then
                out = exp(exponent*log(base))
            else
                out = base**exponent
            end if
            return
        end if
        allocate (children(e%nargs()))
        do k = 1, e%nargs()
            child = exp_form(st, e%arg(k))
            children(k) = child%id
        end do
        select case (e%kind())
        case (NK_ADD)
            out%id = e%a%add(children)
        case (NK_MUL)
            out%id = e%a%mul(children)
        case (NK_FUNC)
            ! Poles of tan, cot, sec and csc become zeros of a denominator.
            child = e
            child%id = children(1)
            select case (chars(e%name()))
            case ("tan")
                out = sin(child)/cos(child)
            case ("cot")
                out = cos(child)/sin(child)
            case ("sec")
                out = 1/cos(child)
            case ("csc")
                out = 1/sin(child)
            case default
                out%id = e%a%func(chars(e%name()), children)
            end select
        end select
    end function exp_form

    function refined(st, e) result(out)
        type(state_t), intent(inout) :: st
        type(expr_t), intent(in) :: e
        type(expr_t) :: out
        type(engine_result_t) :: r
        r = st%positive_t%simplify(positive_form(st, e))
        out = e
        if (r%ok) out = r%value
    end function refined

    !> e with abs(u) = u and log(p*q**n) = log(p) + n*log(q) for u, p and q
    !> that are positive whenever t > 0.
    recursive function positive_form(st, e) result(out)
        type(state_t), intent(inout) :: st
        type(expr_t), intent(in) :: e
        type(expr_t) :: out, child, inner
        integer, allocatable :: children(:)
        integer :: k
        character(:), allocatable :: name

        out = e
        if (e%nargs() == 0) return
        allocate (children(e%nargs()))
        do k = 1, e%nargs()
            child = positive_form(st, e%arg(k))
            children(k) = child%id
        end do
        select case (e%kind())
        case (NK_ADD)
            out%id = e%a%add(children)
        case (NK_MUL)
            out%id = e%a%mul(children)
        case (NK_POW)
            out%id = e%a%pow(children(1), children(2))
            out = dominant_power(st, out)
        case (NK_FUNC)
            name = chars(e%name())
            inner = e
            inner%id = children(1)
            if (name == "sqrt" .and. size(children) == 1) then
                out = inner
                out%id = e%a%pow(children(1), e%a%rat(1_int64, 2_int64))
                out = dominant_power(st, out)
                if (out%kind() == NK_MUL) return
                out%id = e%a%func(name, children)
                return
            else if (name == "abs" .and. size(children) == 1) then
                if (is_positive(st, inner)) then
                    out = inner
                    return
                end if
            else if (name == "log" .and. size(children) == 1) then
                if (is_positive(st, inner) .and. &
                    (inner%kind() == NK_MUL .or. inner%kind() == NK_POW)) then
                    out = log_of_product(st, inner)
                    return
                end if
            end if
            out%id = e%a%func(name, children)
        end select
    end function positive_form

    !> P**r = t**(n*r)*(P/t**n)**r for a polynomial P in t of degree n >= 1
    !> with a positive leading coefficient and a non-integer rational r, so
    !> that the dominant power cancels: sqrt(t**2 + t) = t*sqrt(1 + 1/t).
    function dominant_power(st, e) result(out)
        type(state_t), intent(inout) :: st
        type(expr_t), intent(in) :: e
        type(expr_t) :: out, base, exponent, derivative, scaled
        type(engine_result_t) :: r
        integer :: n
        real(dp) :: v
        logical :: known
        character(:), allocatable :: why

        out = e
        if (e%kind() /= NK_POW) return
        exponent = e%arg(2)
        if (exponent%kind() /= NK_RAT) return
        base = e%arg(1)
        if (.not. depends(base, st%t)) return
        derivative = base
        do n = 1, 8
            r = st%plain%simplify(diff(derivative, st%t))
            if (.not. r%ok) return
            derivative = r%value
            if (.not. depends(derivative, st%t)) exit
        end do
        if (depends(derivative, st%t)) return
        call numeric_value(derivative, v, known, why)
        if (.not. known .or. v <= 0) return
        r = st%plain%expand(base/st%t**n)
        if (.not. r%ok) return
        scaled = r%value
        out = st%t**(n*exponent)*scaled**exponent
    end function dominant_power

    recursive function log_of_product(st, p) result(out)
        type(state_t), intent(inout) :: st
        type(expr_t), intent(in) :: p
        type(expr_t) :: out
        integer :: k
        if (p%kind() == NK_MUL) then
            out = num(p%a, 0)
            do k = 1, p%nargs()
                out = out + log_of_product(st, p%arg(k))
            end do
        else if (p%kind() == NK_POW) then
            out = p%arg(2)*log_of_product(st, p%arg(1))
        else
            out = log(p)
        end if
    end function log_of_product

    !> Positive for every t > 0: t, positive numbers, exp of anything real,
    !> and sums, products and real powers of such terms.
    recursive logical function is_positive(st, e) result(yes)
        type(state_t), intent(inout) :: st
        type(expr_t), intent(in) :: e
        integer :: k
        real(dp) :: v
        logical :: known
        character(:), allocatable :: why

        yes = .false.
        if (e == st%t) then
            yes = .true.
            return
        end if
        select case (e%kind())
        case (NK_ADD, NK_MUL)
            do k = 1, e%nargs()
                if (.not. is_positive(st, e%arg(k))) return
            end do
            yes = .true.
        case (NK_POW)
            if (depends(e%arg(2), st%t)) return
            yes = is_positive(st, e%arg(1))
        case (NK_FUNC)
            yes = chars(e%name()) == "exp"
        case default
            if (depends(e, st%t)) return
            call numeric_value(e, v, known, why)
            yes = known .and. v > 0
        end select
    end function is_positive

    function expanded_square(st, e) result(out)
        type(state_t), intent(inout) :: st
        type(expr_t), intent(in) :: e
        type(expr_t) :: out
        type(engine_result_t) :: r
        r = st%positive_t%expand(e)
        out = e
        if (r%ok) out = r%value
    end function expanded_square

    function simplified(st, e) result(out)
        type(state_t), intent(inout) :: st
        type(expr_t), intent(in) :: e
        type(expr_t) :: out
        out = refined(st, e)
    end function simplified

    logical function same_limit(st, x, y) result(same)
        type(state_t), intent(inout) :: st
        type(limit_value_t), intent(in) :: x, y
        same = x%kind == y%kind
        if (.not. same .or. x%kind /= LIMIT_FINITE) return
        same = is_zero(st, x%value - y%value)
    end function same_limit

    logical function is_zero(st, e) result(yes)
        type(state_t), intent(inout) :: st
        type(expr_t), intent(in) :: e
        type(expr_t) :: s
        s = simplified(st, e)
        yes = s == num(e%a, 0)
    end function is_zero

    logical function negative_number(e) result(yes)
        type(expr_t), intent(in) :: e
        real(dp) :: v
        logical :: known
        character(:), allocatable :: why
        yes = .false.
        if (e%kind() /= NK_INT .and. e%kind() /= NK_RAT) return
        call numeric_value(e, v, known, why)
        yes = known .and. v < 0
    end function negative_number

    recursive logical function depends(e, var) result(yes)
        type(expr_t), intent(in) :: e, var
        integer :: k
        yes = e == var
        if (yes) return
        do k = 1, e%nargs()
            if (depends(e%arg(k), var)) then
                yes = .true.
                return
            end if
        end do
    end function depends

end module fortsym_limit_rules
