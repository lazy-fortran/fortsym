module fortsym_gruntz
    !! Limits at +oo by Gruntz's algorithm (Gruntz, *On computing limits in a
    !! symbolic manipulation system*, ETH Zürich 1996, chapter 3):
    !!
    !! 1. Omega, the set of most rapidly varying subexpressions of f, is found
    !!    by comparing growth: u and v vary alike when log(u)/log(v) tends to a
    !!    nonzero number, and u faster when it tends to oo.
    !! 2. If x itself is in Omega, x is replaced by exp(x) and the search
    !!    repeats one level up.
    !! 3. One element exp(g) with g -> -oo becomes w, and every element exp(h)
    !!    of Omega is written exp(h - c*g)*w**c with c = lim h/g.
    !! 4. f is expanded in w about 0+, with log(w) = g, and its leading term
    !!    c0*w**e0 decides: e0 > 0 gives 0, e0 < 0 gives oo with the sign of
    !!    c0, and e0 = 0 gives lim c0, which varies more slowly than f.
    !!
    !! The expansion is a truncated generalised power series in w that keeps
    !! the order bound of its truncation, so that leading terms which cancel
    !! are recognised and the expansion is repeated with more terms.
    use, intrinsic :: iso_fortran_env, only: int64, dp => real64
    use fortsym_arena, only: arena_t, NK_INT, NK_RAT, NK_ADD, NK_MUL, NK_POW, &
        NK_FUNC, NK_CONST
    use fortsym_string, only: chars, itoa
    use fortsym_expr, only: expr_t, sym, num, rat, exp, log, sin, cos, oo_expr, &
        operator(+), operator(-), operator(*), operator(/), operator(**), &
        operator(==)
    use fortsym_subs, only: subs
    use fortsym_diff, only: diff
    use fortsym_numeric, only: numeric_value
    use fortsym_limits, only: limit_of, limit_value_t, plus_infinity, TWO_SIDED, &
        LIMIT_FINITE, LIMIT_PLUS_INF, LIMIT_MINUS_INF
    use fortsym_engine, only: engine_result_t, VERDICT_TRUE
    use fortsym_engine_native, only: native_engine_t
    implicit none
    private

    public :: gruntz_limit, generalized_series

    integer, parameter :: max_depth = 10
    integer, parameter :: orders(3) = [4, 8, 16]
    ! Exponents whose numeric values differ by less are taken as equal.
    real(dp), parameter :: tolerance = 1.0e-10_dp

    !> sum_i c(i)*w**x(i) + O(w**bx), exponents increasing; v holds their
    !> numeric values, which order the terms.
    type :: series_t
        integer :: n = 0
        type(expr_t), allocatable :: c(:), x(:)
        real(dp), allocatable :: v(:)
        logical :: bounded = .false.
        type(expr_t) :: bx
        real(dp) :: bv = 0
    end type series_t

    type :: context_t
        type(expr_t) :: x
        integer :: order = 4
        integer :: serial = 0
    end type context_t

contains

    !> lim f as x -> +oo. engine should know x > 0.
    function gruntz_limit(engine, f, x, ok, why) result(r)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: f, x
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(limit_value_t) :: r
        type(context_t) :: ctx

        ctx%x = x
        r = limit_inf(engine, ctx, f, 0, ok, why)
    end function gruntz_limit

    !> The terms of f in (x - a), or in 1/x for a = oo, with exponents up to
    !> order: Laurent and Puiseux terms, and log(x - a) in the coefficients.
    function generalized_series(engine, f, x, a, order, ok, why) result(out)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: f, x, a
        integer, intent(in) :: order
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: out, w, shifted_f, base, term
        type(context_t) :: ctx
        type(series_t) :: s
        logical :: at_infinity
        integer :: attempt, k

        ok = .false.
        out = num(f%a, 0)
        ctx%x = x
        w = sym(f%a, "w_series")
        at_infinity = a == oo_expr(f%a)
        if (at_infinity) then
            shifted_f = subs(f, x, 1/w)
            base = 1/x
        else
            shifted_f = subs(f, x, a + w)
            base = x - a
        end if
        shifted_f = prepared(engine, ctx, shifted_f)
        do attempt = 1, 4
            ctx%order = (order + 4)*2**attempt
            call series_of(engine, ctx, shifted_f, w, log(w), s, ok, why)
            if (.not. ok) return
            if (.not. s%bounded .or. s%bv > order + tolerance) exit
        end do
        if (s%bounded .and. s%bv <= order + tolerance) then
            ok = .false.
            why = "the expansion does not reach the requested order"
            return
        end if
        do k = 1, s%n
            if (s%v(k) > order + tolerance) exit
            term = subs(s%c(k), log(w), log(base))
            if (abs(s%v(k)) > tolerance) term = term*base**s%x(k)
            out = out + term
        end do
        out = simplified(engine, subs(out, w, base))
        ok = .true.
        why = ""
    end function generalized_series

    recursive function limit_inf(engine, ctx, f, depth, ok, why) result(r)
        type(native_engine_t), intent(inout) :: engine
        type(context_t), intent(inout) :: ctx
        type(expr_t), intent(in) :: f
        integer, intent(in) :: depth
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(limit_value_t) :: r
        type(expr_t), allocatable :: omega(:)
        type(expr_t) :: e, c0
        real(dp) :: lead
        integer :: s

        ok = .false.
        r%kind = LIMIT_FINITE
        if (depth > max_depth) then
            why = "the comparisons of growth recurse deeper than allowed"
            return
        end if
        if (.not. depends(f, ctx%x)) then
            r%value = simplified(engine, f)
            ok = .true.
            why = ""
            return
        end if
        r = limit_of(f%a, f, ctx%x, plus_infinity(), TWO_SIDED, ok, why)
        if (ok) return
        e = prepared(engine, ctx, f)
        call mrv(engine, ctx, e, depth, omega, ok, why)
        if (.not. ok) return
        if (size(omega) == 0) then
            r%value = simplified(engine, e)
            ok = .true.
            why = ""
            return
        end if
        if (contains_expr(omega, ctx%x)) then
            r = limit_inf(engine, ctx, move_up(engine, ctx, e), depth + 1, ok, why)
            return
        end if
        call leadterm(engine, ctx, e, omega, depth, c0, lead, ok, why)
        if (.not. ok) return
        if (lead > tolerance) then
            r%value = num(f%a, 0)
        else if (lead < -tolerance) then
            call sign_inf(engine, ctx, c0, depth + 1, s, ok, why)
            if (.not. ok) return
            if (s == 0) then
                ok = .false.
                why = "the leading coefficient has no sign"
                return
            end if
            r%kind = LIMIT_PLUS_INF
            if (s < 0) r%kind = LIMIT_MINUS_INF
        else
            r = limit_inf(engine, ctx, c0, depth + 1, ok, why)
        end if
    end function limit_inf

    !> The sign of f for large x.
    recursive subroutine sign_inf(engine, ctx, f, depth, s, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(context_t), intent(inout) :: ctx
        type(expr_t), intent(in) :: f
        integer, intent(in) :: depth
        integer, intent(out) :: s
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: omega(:)
        type(expr_t) :: e, c0
        real(dp) :: v, lead

        s = 0
        ok = .false.
        if (depth > max_depth) then
            why = "the sign recursion is deeper than allowed"
            return
        end if
        if (.not. depends(f, ctx%x)) then
            call numeric_value(simplified(engine, f), v, ok, why)
            if (.not. ok) then
                why = "the sign of a constant is not known numerically"
                return
            end if
            if (v > 0) s = 1
            if (v < 0) s = -1
            why = ""
            return
        end if
        e = prepared(engine, ctx, f)
        call mrv(engine, ctx, e, depth, omega, ok, why)
        if (.not. ok) return
        if (contains_expr(omega, ctx%x)) then
            call sign_inf(engine, ctx, move_up(engine, ctx, e), depth + 1, s, ok, why)
            return
        end if
        if (size(omega) == 0) then
            call sign_inf(engine, ctx, simplified(engine, e), depth + 1, s, ok, why)
            return
        end if
        call leadterm(engine, ctx, e, omega, depth, c0, lead, ok, why)
        if (.not. ok) return
        call sign_inf(engine, ctx, c0, depth + 1, s, ok, why)
    end subroutine sign_inf

    ! ----------------------------------------------------- most rapidly varying

    recursive subroutine mrv(engine, ctx, e, depth, omega, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(context_t), intent(inout) :: ctx
        type(expr_t), intent(in) :: e
        integer, intent(in) :: depth
        type(expr_t), allocatable, intent(out) :: omega(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: part(:)
        type(limit_value_t) :: inner
        integer :: k

        allocate (omega(0))
        ok = .true.
        why = ""
        if (.not. depends(e, ctx%x)) return
        if (e == ctx%x) then
            omega = [e]
            return
        end if
        select case (e%kind())
        case (NK_ADD, NK_MUL)
            do k = 1, e%nargs()
                call mrv(engine, ctx, e%arg(k), depth, part, ok, why)
                if (.not. ok) return
                call mrv_max(engine, ctx, omega, part, depth, ok, why)
                if (.not. ok) return
            end do
        case (NK_POW)
            if (depends(e%arg(2), ctx%x)) then
                ok = .false.
                why = "a power with a variable exponent survived the rewrite"
                return
            end if
            call mrv(engine, ctx, e%arg(1), depth, omega, ok, why)
        case (NK_FUNC)
            if (e%nargs() /= 1) then
                ok = .false.
                why = "a function of several arguments"
                return
            end if
            call mrv(engine, ctx, e%arg(1), depth, omega, ok, why)
            if (.not. ok) return
            if (chars(e%name()) == "exp") then
                inner = limit_inf(engine, ctx, e%arg(1), depth + 1, ok, why)
                if (.not. ok) return
                if (inner%kind /= LIMIT_FINITE) then
                    part = [e]
                    call mrv_max(engine, ctx, omega, part, depth, ok, why)
                end if
            end if
        case default
            ok = .false.
            why = "an unsupported node in the expression"
        end select
    end subroutine mrv

    !> The faster of two sets of equal growth, or their union.
    recursive subroutine mrv_max(engine, ctx, omega, other, depth, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(context_t), intent(inout) :: ctx
        type(expr_t), allocatable, intent(inout) :: omega(:)
        type(expr_t), intent(in) :: other(:)
        integer, intent(in) :: depth
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        integer :: c, k

        ok = .true.
        why = ""
        if (size(other) == 0) return
        if (size(omega) == 0) then
            omega = other
            return
        end if
        call compare_growth(engine, ctx, omega(1), other(1), depth, c, ok, why)
        if (.not. ok) return
        if (c < 0) then
            omega = other
        else if (c == 0) then
            do k = 1, size(other)
                if (.not. contains_expr(omega, other(k))) omega = [omega, other(k)]
            end do
        end if
    end subroutine mrv_max

    !> c = 1 when u varies faster than v, -1 when slower, 0 when alike.
    recursive subroutine compare_growth(engine, ctx, u, v, depth, c, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(context_t), intent(inout) :: ctx
        type(expr_t), intent(in) :: u, v
        integer, intent(in) :: depth
        integer, intent(out) :: c
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(limit_value_t) :: ratio

        c = 0
        ratio = limit_inf(engine, ctx, simplified(engine, log_of(ctx, u)/log_of(ctx, v)), &
            depth + 1, ok, why)
        if (.not. ok) return
        if (ratio%kind /= LIMIT_FINITE) then
            c = 1
        else if (is_zero(engine, ratio%value)) then
            c = -1
        end if
    end subroutine compare_growth

    function log_of(ctx, u) result(l)
        type(context_t), intent(in) :: ctx
        type(expr_t), intent(in) :: u
        type(expr_t) :: l
        if (u == ctx%x) then
            l = log(u)
        else
            l = u%arg(1)
        end if
    end function log_of

    ! ------------------------------------------------------------- rewriting

    !> The leading term c0*w**(p/q) of e in w, one element of omega.
    recursive subroutine leadterm(engine, ctx, e, omega, depth, c0, lead, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(context_t), intent(inout) :: ctx
        type(expr_t), intent(in) :: e
        type(expr_t), intent(in) :: omega(:)
        integer, intent(in) :: depth
        type(expr_t), intent(out) :: c0
        real(dp), intent(out) :: lead
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: sorted(:)
        type(expr_t) :: g, w, rewritten, h, cfac, replacement
        type(limit_value_t) :: lg, ratio
        type(series_t) :: s
        integer :: k, j, attempt
        logical :: swapped

        c0 = e
        lead = 0
        ! w = exp(g) with g -> -oo
        g = omega(1)%arg(1)
        lg = limit_inf(engine, ctx, g, depth + 1, ok, why)
        if (.not. ok) return
        if (lg%kind == LIMIT_PLUS_INF) g = simplified(engine, -g)
        ctx%serial = ctx%serial + 1
        w = sym(e%a, "w_gruntz_"//itoa(ctx%serial))
        ! Largest elements first, so that an element inside another one is
        ! replaced after the outer one has been rewritten.
        sorted = omega
        do k = 1, size(sorted)
            swapped = .false.
            do j = 1, size(sorted) - k
                if (sorted(j)%node_count() < sorted(j + 1)%node_count()) then
                    h = sorted(j)
                    sorted(j) = sorted(j + 1)
                    sorted(j + 1) = h
                    swapped = .true.
                end if
            end do
            if (.not. swapped) exit
        end do
        rewritten = e
        do k = 1, size(sorted)
            h = sorted(k)%arg(1)
            ratio = limit_inf(engine, ctx, simplified(engine, h/g), depth + 1, ok, why)
            if (.not. ok) return
            if (ratio%kind /= LIMIT_FINITE) then
                ok = .false.
                why = "two elements of the most rapidly varying set do not compare"
                return
            end if
            cfac = simplified(engine, ratio%value)
            if (.not. finite_value(cfac)) then
                ok = .false.
                why = "the growth ratio has no numeric value"
                return
            end if
            replacement = exp(simplified(engine, h - cfac*g))*w**cfac
            rewritten = subs(rewritten, sorted(k), replacement)
        end do
        do attempt = 1, size(orders)
            ctx%order = orders(attempt)
            call series_of(engine, ctx, rewritten, w, g, s, ok, why)
            if (.not. ok) return
            if (s%n > 0) then
                c0 = s%c(1)
                lead = s%v(1)
                if (depends(c0, w)) then
                    ok = .false.
                    why = "the leading coefficient still depends on the expansion variable"
                    return
                end if
                ok = .true.
                why = ""
                return
            end if
        end do
        ok = .false.
        why = "the expansion cancels to every order tried"
    end subroutine leadterm

    !> x -> exp(x), with log(exp(u)) = u for real u.
    function move_up(engine, ctx, e) result(out)
        type(native_engine_t), intent(inout) :: engine
        type(context_t), intent(inout) :: ctx
        type(expr_t), intent(in) :: e
        type(expr_t) :: out
        out = simplified(engine, log_exp(subs(e, ctx%x, exp(ctx%x))))
    end function move_up

    recursive function log_exp(e) result(out)
        type(expr_t), intent(in) :: e
        type(expr_t) :: out, child
        integer, allocatable :: children(:)
        integer :: k
        out = e
        if (e%nargs() == 0) return
        if (e%kind() == NK_FUNC .and. e%nargs() == 1) then
            if (chars(e%name()) == "log") then
                child = e%arg(1)
                if (child%kind() == NK_FUNC .and. child%nargs() == 1) then
                    if (chars(child%name()) == "exp") then
                        out = log_exp(child%arg(1))
                        return
                    end if
                end if
            end if
        end if
        allocate (children(e%nargs()))
        do k = 1, e%nargs()
            child = log_exp(e%arg(k))
            children(k) = child%id
        end do
        out = rebuilt(e, children)
    end function log_exp

    !> f**g with g depending on x as exp(g*log(f)), sqrt(u) as u**(1/2) and
    !> tan, cot, sec and csc through sin and cos.
    recursive function prepared(engine, ctx, e) result(out)
        type(native_engine_t), intent(inout) :: engine
        type(context_t), intent(inout) :: ctx
        type(expr_t), intent(in) :: e
        type(expr_t) :: out, child, base, exponent
        integer, allocatable :: children(:)
        integer :: k
        out = e
        if (e%nargs() == 0) return
        allocate (children(e%nargs()))
        do k = 1, e%nargs()
            child = prepared(engine, ctx, e%arg(k))
            children(k) = child%id
        end do
        if (e%kind() == NK_POW) then
            base = e
            base%id = children(1)
            exponent = e
            exponent%id = children(2)
            if (depends(exponent, ctx%x)) then
                out = exp(exponent*log(base))
                return
            end if
        else if (e%kind() == NK_FUNC .and. e%nargs() == 1) then
            child = e
            child%id = children(1)
            select case (chars(e%name()))
            case ("sqrt")
                out = child**(num(e%a, 1)/2)
                return
            case ("tan")
                out = sin(child)/cos(child)
                return
            case ("cot")
                out = cos(child)/sin(child)
                return
            case ("sec")
                out = 1/cos(child)
                return
            case ("csc")
                out = 1/sin(child)
                return
            end select
        end if
        out = rebuilt(e, children)
    end function prepared

    function rebuilt(e, children) result(out)
        type(expr_t), intent(in) :: e
        integer, intent(in) :: children(:)
        type(expr_t) :: out
        out = e
        select case (e%kind())
        case (NK_ADD)
            out%id = e%a%add(children)
        case (NK_MUL)
            out%id = e%a%mul(children)
        case (NK_POW)
            out%id = e%a%pow(children(1), children(2))
        case (NK_FUNC)
            out%id = e%a%func(chars(e%name()), children)
        end select
    end function rebuilt

    ! ---------------------------------------------------------------- series

    !> The truncated expansion of e in w about 0+, with log(w) = g.
    recursive subroutine series_of(engine, ctx, e, w, g, s, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(context_t), intent(inout) :: ctx
        type(expr_t), intent(in) :: e, w, g
        type(series_t), intent(out) :: s
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(series_t) :: part, total
        integer :: k
        character(:), allocatable :: name

        ok = .true.
        why = ""
        if (.not. depends(e, w)) then
            s = term_series(ctx, e, num(e%a, 0))
            return
        end if
        if (e == w) then
            s = term_series(ctx, num(e%a, 1), num(e%a, 1))
            return
        end if
        select case (e%kind())
        case (NK_ADD)
            total = empty_series()
            do k = 1, e%nargs()
                call series_of(engine, ctx, e%arg(k), w, g, part, ok, why)
                if (.not. ok) return
                total = series_add(engine, ctx, total, part)
            end do
            s = total
        case (NK_MUL)
            total = term_series(ctx, num(e%a, 1), num(e%a, 0))
            do k = 1, e%nargs()
                call series_of(engine, ctx, e%arg(k), w, g, part, ok, why)
                if (.not. ok) return
                total = series_mul(engine, ctx, total, part)
            end do
            s = total
        case (NK_POW)
            if (depends(e%arg(2), w)) then
                ok = .false.
                why = "a power whose exponent depends on the expansion variable"
                return
            end if
            call series_of(engine, ctx, e%arg(1), w, g, part, ok, why)
            if (.not. ok) return
            call series_pow(engine, ctx, part, e%arg(2), s, ok, why)
        case (NK_FUNC)
            if (e%nargs() /= 1) then
                ok = .false.
                why = "a function of several arguments in the expansion"
                return
            end if
            call series_of(engine, ctx, e%arg(1), w, g, part, ok, why)
            if (.not. ok) return
            name = chars(e%name())
            select case (name)
            case ("exp")
                call series_exp(engine, ctx, part, s, ok, why)
            case ("log")
                call series_log(engine, ctx, part, g, s, ok, why)
            case ("abs")
                call series_abs(engine, ctx, part, s, ok, why)
            case ("sin", "cos", "sinh", "cosh", "tanh", "atan", "asinh", "erf", "erfc", &
                    "asin", "acos", "atanh", "acosh", "gamma")
                call series_function(engine, ctx, name, part, s, ok, why)
            case default
                ok = .false.
                why = name//" is not known to be analytic at the expansion point"
            end select
        case default
            ok = .false.
            why = "an unsupported node in the expansion"
        end select
    end subroutine series_of

    function empty_series() result(s)
        type(series_t) :: s
        s%n = 0
        allocate (s%c(0), s%x(0), s%v(0))
        s%bounded = .false.
        s%bv = 0
    end function empty_series

    !> c*w**x, exact; x must have a numeric value.
    function term_series(ctx, c, x) result(s)
        type(context_t), intent(in) :: ctx
        type(expr_t), intent(in) :: c, x
        type(series_t) :: s
        s = empty_series()
        call insert_term(s, c, x, exponent_value(x))
    end function term_series

    function series_add(engine, ctx, a, b) result(s)
        type(native_engine_t), intent(inout) :: engine
        type(context_t), intent(in) :: ctx
        type(series_t), intent(in) :: a, b
        type(series_t) :: s
        type(series_t) :: merged
        integer :: k

        merged = empty_series()
        call min_bound(a, b, merged)
        do k = 1, a%n
            call insert_term(merged, a%c(k), a%x(k), a%v(k))
        end do
        do k = 1, b%n
            call insert_term(merged, b%c(k), b%x(k), b%v(k))
        end do
        s = normalised(engine, ctx, merged)
    end function series_add

    function series_mul(engine, ctx, a, b) result(s)
        type(native_engine_t), intent(inout) :: engine
        type(context_t), intent(in) :: ctx
        type(series_t), intent(in) :: a, b
        type(series_t) :: s
        type(series_t) :: product, one, two
        type(expr_t) :: la, lb
        real(dp) :: lva, lvb
        integer :: i, j

        product = empty_series()
        if ((a%n == 0 .and. .not. a%bounded) .or. (b%n == 0 .and. .not. b%bounded)) then
            s = product
            return
        end if
        ! bound = min(lead(a) + bound(b), lead(b) + bound(a)); the lead of a
        ! series without known terms is its bound.
        call lead_exponent(a, la, lva)
        call lead_exponent(b, lb, lvb)
        one = empty_series()
        two = empty_series()
        if (b%bounded) call set_bound(one, la + b%bx, lva + b%bv)
        if (a%bounded) call set_bound(two, lb + a%bx, lvb + a%bv)
        call min_bound(one, two, product)
        do i = 1, a%n
            do j = 1, b%n
                call insert_term(product, a%c(i)*b%c(j), a%x(i) + b%x(j), &
                    a%v(i) + b%v(j))
            end do
        end do
        s = normalised(engine, ctx, product)
    end function series_mul

    !> a**e for e free of w: c**e*w**(lead*e)*(1 + t)**e by the binomial
    !> series, or by repeated products for a small natural e.
    recursive subroutine series_pow(engine, ctx, a, e, s, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(context_t), intent(inout) :: ctx
        type(series_t), intent(in) :: a
        type(expr_t), intent(in) :: e
        type(series_t), intent(out) :: s
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(series_t) :: t, power, total, factor
        type(expr_t) :: binomial, shift
        integer :: k, n

        ok = .true.
        why = ""
        if (a%n == 0) then
            ! The base cancels to this order: the caller repeats with more terms.
            s = a
            return
        end if
        if (e%kind() == NK_INT) then
            n = int(e%int_value())
            if (n >= 0 .and. n <= 8) then
                total = term_series(ctx, num(e%a, 1), num(e%a, 0))
                do k = 1, n
                    total = series_mul(engine, ctx, total, a)
                end do
                s = total
                return
            end if
        end if
        shift = simplified(engine, a%x(1)*e)
        if (.not. finite_value(shift)) then
            ok = .false.
            why = "a power of a vanishing or diverging term with a non-numeric exponent"
            return
        end if
        t = unit_rest(engine, ctx, a)
        total = term_series(ctx, num(e%a, 1), num(e%a, 0))
        power = total
        binomial = num(e%a, 1)
        do k = 1, ctx%order
            if (t%n == 0) exit
            power = series_mul(engine, ctx, power, t)
            binomial = simplified(engine, binomial*(e - (k - 1))/k)
            factor = power
            factor%c(:factor%n) = scaled(factor%c(:factor%n), binomial)
            total = series_add(engine, ctx, total, factor)
        end do
        call truncate_tail(t, ctx%order, total)
        s = shifted(series_mul(engine, ctx, term_series(ctx, simplified(engine, &
            a%c(1)**e), num(e%a, 0)), total), shift)
    end subroutine series_pow

    recursive subroutine series_exp(engine, ctx, a, s, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(context_t), intent(inout) :: ctx
        type(series_t), intent(in) :: a
        type(series_t), intent(out) :: s
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(series_t) :: t, power, total, factor
        type(expr_t) :: a0, coefficient
        integer :: k

        call split_constant(ctx, a, a0, t, ok)
        if (.not. ok) then
            why = "exp of a term that diverges in the expansion variable"
            return
        end if
        total = term_series(ctx, num(a0%a, 1), num(a0%a, 0))
        power = total
        coefficient = num(a0%a, 1)
        do k = 1, ctx%order
            if (t%n == 0) exit
            power = series_mul(engine, ctx, power, t)
            coefficient = coefficient/k
            factor = power
            factor%c(:factor%n) = scaled(factor%c(:factor%n), coefficient)
            total = series_add(engine, ctx, total, factor)
        end do
        call truncate_tail(t, ctx%order, total)
        s = series_mul(engine, ctx, term_series(ctx, simplified(engine, exp(a0)), &
            num(a0%a, 0)), total)
        why = ""
    end subroutine series_exp

    recursive subroutine series_log(engine, ctx, a, g, s, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(context_t), intent(inout) :: ctx
        type(series_t), intent(in) :: a
        type(expr_t), intent(in) :: g
        type(series_t), intent(out) :: s
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(series_t) :: t, power, total, factor
        integer :: k

        ok = .true.
        why = ""
        if (a%n == 0) then
            s = a
            return
        end if
        ! log(c*w**e*(1 + t)) = log(c) + e*g + log(1 + t)
        t = unit_rest(engine, ctx, a)
        total = term_series(ctx, simplified(engine, log(a%c(1)) + a%x(1)*g), &
            num(g%a, 0))
        power = term_series(ctx, num(g%a, 1), num(g%a, 0))
        do k = 1, ctx%order
            if (t%n == 0) exit
            power = series_mul(engine, ctx, power, t)
            factor = power
            factor%c(:factor%n) = scaled(factor%c(:factor%n), num(g%a, (-1)**(k + 1))/k)
            total = series_add(engine, ctx, total, factor)
        end do
        call truncate_tail(t, ctx%order, total)
        s = total
    end subroutine series_log

    !> abs(u) = sign(c)*u for the leading coefficient c of u.
    recursive subroutine series_abs(engine, ctx, a, s, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(context_t), intent(inout) :: ctx
        type(series_t), intent(in) :: a
        type(series_t), intent(out) :: s
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        integer :: sign, k

        s = a
        ok = .true.
        why = ""
        if (a%n == 0) return
        call sign_inf(engine, ctx, a%c(1), 0, sign, ok, why)
        if (.not. ok .or. sign == 0) then
            ok = .false.
            why = "abs of a term whose leading coefficient has no known sign"
            return
        end if
        if (sign < 0) then
            do k = 1, s%n
                s%c(k) = -s%c(k)
            end do
        end if
    end subroutine series_abs

    !> f(a0 + t) = sum_k f^(k)(a0)/k! t**k for an argument without negative
    !> powers of w.
    recursive subroutine series_function(engine, ctx, name, a, s, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(context_t), intent(inout) :: ctx
        character(*), intent(in) :: name
        type(series_t), intent(in) :: a
        type(series_t), intent(out) :: s
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(series_t) :: t, power, total, factor
        type(expr_t) :: a0, z, derivative, coefficient, f, value
        integer :: k

        call split_constant(ctx, a, a0, t, ok)
        if (.not. ok) then
            why = name//" of a term that diverges in the expansion variable"
            return
        end if
        z = sym(a0%a, "z_gruntz")
        f = z
        f%id = a0%a%func(name, [z%id])
        derivative = f
        value = simplified(engine, subs(f, z, a0))
        if (.not. finite_coefficient(value)) then
            ok = .false.
            why = name//" has a pole at the expansion point"
            return
        end if
        total = term_series(ctx, value, num(a0%a, 0))
        power = term_series(ctx, num(a0%a, 1), num(a0%a, 0))
        coefficient = num(a0%a, 1)
        do k = 1, ctx%order
            if (t%n == 0) exit
            power = series_mul(engine, ctx, power, t)
            derivative = diff(derivative, z)
            coefficient = coefficient/k
            factor = power
            value = simplified(engine, coefficient*subs(derivative, z, a0))
            if (.not. finite_coefficient(value)) then
                ok = .false.
                why = name//" is not analytic at the expansion point"
                return
            end if
            factor%c(:factor%n) = scaled(factor%c(:factor%n), value)
            total = series_add(engine, ctx, total, factor)
        end do
        call truncate_tail(t, ctx%order, total)
        s = total
        why = ""
    end subroutine series_function

    !> A coefficient that is not a pole or an undefined value.
    logical function finite_coefficient(c) result(yes)
        type(expr_t), intent(in) :: c
        real(dp) :: v
        logical :: known
        character(:), allocatable :: why
        yes = .not. has_infinity(c)
        if (.not. yes) return
        call numeric_value(c, v, known, why)
        if (known) yes = abs(v) < huge(1.0_dp)
    end function finite_coefficient

    recursive logical function has_infinity(e) result(yes)
        type(expr_t), intent(in) :: e
        integer :: k
        character(:), allocatable :: name
        yes = .false.
        if (e%nargs() == 0) then
            if (e%kind() == NK_CONST) then
                name = chars(e%name())
                yes = name == "oo" .or. name == "zoo" .or. name == "nan"
            end if
            return
        end if
        do k = 1, e%nargs()
            if (has_infinity(e%arg(k))) then
                yes = .true.
                return
            end if
        end do
    end function has_infinity

    !> a = a0 + t with t of positive exponents; .false. when a has a negative
    !> exponent or its constant term is not known.
    subroutine split_constant(ctx, a, a0, t, ok)
        type(context_t), intent(in) :: ctx
        type(series_t), intent(in) :: a
        type(expr_t), intent(out) :: a0
        type(series_t), intent(out) :: t
        logical, intent(out) :: ok
        integer :: k
        ok = .false.
        a0 = num(ctx%x%a, 0)
        t = empty_series()
        t%bounded = a%bounded
        if (a%bounded) then
            t%bx = a%bx
            t%bv = a%bv
            if (a%bv <= tolerance) return
        end if
        if (a%n > 0) then
            if (a%v(1) < -tolerance) return
        end if
        do k = 1, a%n
            if (abs(a%v(k)) <= tolerance) then
                a0 = a%c(k)
            else
                call insert_term(t, a%c(k), a%x(k), a%v(k))
            end if
        end do
        ok = .true.
    end subroutine split_constant

    !> a/(c*w**e) - 1 for the leading term c*w**e of a.
    function unit_rest(engine, ctx, a) result(t)
        type(native_engine_t), intent(inout) :: engine
        type(context_t), intent(in) :: ctx
        type(series_t), intent(in) :: a
        type(series_t) :: t
        integer :: k
        t = empty_series()
        do k = 2, a%n
            call insert_term(t, simplified(engine, a%c(k)/a%c(1)), &
                simplified(engine, a%x(k) - a%x(1)), a%v(k) - a%v(1))
        end do
        t%bounded = a%bounded
        if (a%bounded) then
            t%bx = simplified(engine, a%bx - a%x(1))
            t%bv = a%bv - a%v(1)
        end if
        t = normalised(engine, ctx, t)
    end function unit_rest

    !> After sum_{k<=order} c_k t**k the bound is at most (order + 1) times
    !> the leading exponent of t.
    subroutine truncate_tail(t, order, total)
        type(series_t), intent(in) :: t
        integer, intent(in) :: order
        type(series_t), intent(inout) :: total
        type(series_t) :: tail
        integer :: k
        if (t%n == 0) return
        tail = empty_series()
        call set_bound(tail, (order + 1)*t%x(1), (order + 1)*t%v(1))
        call min_bound(total, tail, total)
        do k = 1, total%n
            if (total%v(k) >= total%bv - tolerance .and. total%bounded) then
                total%n = k - 1
                return
            end if
        end do
    end subroutine truncate_tail

    function shifted(a, x) result(s)
        type(series_t), intent(in) :: a
        type(expr_t), intent(in) :: x
        type(series_t) :: s
        integer :: k
        real(dp) :: v
        s = a
        v = exponent_value(x)
        do k = 1, s%n
            s%x(k) = s%x(k) + x
            s%v(k) = s%v(k) + v
        end do
        if (s%bounded) then
            s%bx = s%bx + x
            s%bv = s%bv + v
        end if
    end function shifted

    function scaled(c, factor) result(out)
        type(expr_t), intent(in) :: c(:), factor
        type(expr_t) :: out(size(c))
        integer :: k
        do k = 1, size(c)
            out(k) = c(k)*factor
        end do
    end function scaled

    !> Coefficients simplified, zeros dropped, terms at or beyond the bound
    !> dropped, at most ctx%order terms kept.
    function normalised(engine, ctx, a) result(s)
        type(native_engine_t), intent(inout) :: engine
        type(context_t), intent(in) :: ctx
        type(series_t), intent(in) :: a
        type(series_t) :: s
        type(expr_t) :: c
        integer :: k
        s = empty_series()
        s%bounded = a%bounded
        if (a%bounded) then
            s%bx = a%bx
            s%bv = a%bv
        end if
        do k = 1, a%n
            if (s%bounded .and. a%v(k) >= s%bv - tolerance) exit
            c = simplified(engine, a%c(k))
            if (is_zero(engine, c)) cycle
            if (s%n == ctx%order) then
                call set_bound(s, a%x(k), a%v(k))
                exit
            end if
            s%n = s%n + 1
            s%c = [s%c, c]
            s%x = [s%x, simplified(engine, a%x(k))]
            s%v = [s%v, a%v(k)]
        end do
    end function normalised

    !> Adds c*w**x in exponent order, combining equal exponents.
    subroutine insert_term(s, c, x, v)
        type(series_t), intent(inout) :: s
        type(expr_t), intent(in) :: c, x
        real(dp), intent(in) :: v
        integer :: k, at
        at = s%n + 1
        do k = 1, s%n
            if (abs(s%v(k) - v) <= tolerance) then
                s%c(k) = s%c(k) + c
                return
            end if
            if (v < s%v(k)) then
                at = k
                exit
            end if
        end do
        s%c = [s%c(:at - 1), c, s%c(at:s%n)]
        s%x = [s%x(:at - 1), x, s%x(at:s%n)]
        s%v = [s%v(:at - 1), v, s%v(at:s%n)]
        s%n = s%n + 1
    end subroutine insert_term

    subroutine lead_exponent(a, x, v)
        type(series_t), intent(in) :: a
        type(expr_t), intent(out) :: x
        real(dp), intent(out) :: v
        if (a%n > 0) then
            x = a%x(1)
            v = a%v(1)
        else
            x = a%bx
            v = a%bv
        end if
    end subroutine lead_exponent

    subroutine set_bound(s, x, v)
        type(series_t), intent(inout) :: s
        type(expr_t), intent(in) :: x
        real(dp), intent(in) :: v
        s%bounded = .true.
        s%bx = x
        s%bv = v
    end subroutine set_bound

    !> out takes the smaller bound of a and b.
    subroutine min_bound(a, b, out)
        type(series_t), intent(in) :: a, b
        type(series_t), intent(inout) :: out
        if (.not. a%bounded .and. .not. b%bounded) then
            out%bounded = .false.
        else if (.not. b%bounded .or. (a%bounded .and. a%bv <= b%bv)) then
            call set_bound(out, a%bx, a%bv)
        else
            call set_bound(out, b%bx, b%bv)
        end if
    end subroutine min_bound

    !> The numeric value of an exponent; exponents are numbers such as 1/2
    !> or log(3)/log(5).
    function exponent_value(x) result(v)
        type(expr_t), intent(in) :: x
        real(dp) :: v
        logical :: known
        character(:), allocatable :: why
        call numeric_value(x, v, known, why)
        if (.not. known) v = huge(1.0_dp)
    end function exponent_value

    logical function finite_value(x) result(yes)
        type(expr_t), intent(in) :: x
        yes = exponent_value(x) < huge(1.0_dp)
    end function finite_value

    ! --------------------------------------------------------------- helpers

    function simplified(engine, e) result(s)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: e
        type(expr_t) :: s
        type(engine_result_t) :: r
        r = engine%simplify(e)
        s = e
        if (r%ok) s = r%value
    end function simplified

    logical function is_zero(engine, e) result(yes)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: e
        type(engine_result_t) :: r
        yes = e == num(e%a, 0)
        if (yes) return
        r = engine%zero_test(e)
        yes = r%ok .and. r%verdict == VERDICT_TRUE
    end function is_zero

    logical function contains_expr(list, e) result(yes)
        type(expr_t), intent(in) :: list(:), e
        integer :: k
        yes = .false.
        do k = 1, size(list)
            if (list(k) == e) then
                yes = .true.
                return
            end if
        end do
    end function contains_expr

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

end module fortsym_gruntz
