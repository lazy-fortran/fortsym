module fortsym_infinite_sums
    !! Sums over var = lower, lower + 1, ... to infinity in closed form. The
    !! rules, tried in this order:
    !!
    !! - geometric: f(k+1)/f(k) = r without k and |r| < 1 gives f(lower)/(1 - r);
    !! - exponential: f(k+1)/f(k) = x/(k + 1) gives f(0)*exp(x) less the terms
    !!   below lower;
    !! - polylogarithm: f = c z**k/k**m with numeric z, |z| <= 1, gives
    !!   c polylog(m, z) less the terms below lower;
    !! - rational: the partial fractions c/(k + b)**m with integer b. Terms with
    !!   m = 1 telescope when their coefficients sum to zero, and m >= 2 gives
    !!   zeta(m) less the terms below lower, with zeta(m) = rational*pi**m for
    !!   even m;
    !! - Gosper: a hypergeometric antidifference S gives lim S(K) - S(lower)
    !!   when the limit is finite;
    !! - divergence: a term that does not tend to zero gives oo or -oo by its
    !!   sign, as does a rational term with a polynomial part or a 1/k tail.
    !!
    !! Anything else is refused with the reason.
    use, intrinsic :: iso_fortran_env, only: int64
    use fortsym_arena, only: arena_t, NK_INT, NK_RAT, NK_ADD, NK_MUL, NK_POW, NK_FUNC
    use fortsym_string, only: chars
    use fortsym_expr, only: expr_t, num, rat, pi_expr, oo_expr, exp, gamma, polylog, func, &
        operator(+), operator(-), operator(*), operator(/), operator(**), &
        operator(==)
    use fortsym_subs, only: subs
    use fortsym_diff, only: diff
    use fortsym_numeric, only: numeric_value
    use fortsym_poly, only: poly_apart
    use fortsym_limits, only: limit_of, limit_value_t, plus_infinity, TWO_SIDED, &
        LIMIT_FINITE, LIMIT_PLUS_INF
    use fortsym_engine, only: engine_result_t
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use fortsym_gosper, only: gosper_antidifference, hypergeometric_ratio
    use fortsym_limit_rules, only: limit_by_rules
    implicit none
    private

    public :: infinite_sum

    ! Terms below lower are added one by one; this bounds that work.
    integer(int64), parameter :: max_offset = 10000_int64

contains

    !> The sum of body over var = lower, lower + 1, ... with ok = .false. and
    !> the reason when no rule applies.
    function infinite_sum(a, body, var, lower, ok, why) result(s)
        type(arena_t), target, intent(inout) :: a
        type(expr_t), intent(in) :: body, var, lower
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: s
        type(native_engine_t) :: engine
        type(expr_t) :: ratio, x
        character(:), allocatable :: reason, gosper_why
        logical :: hypergeometric

        engine = make_native_engine(a)
        s = num(a, 0)
        ok = .false.
        why = ""
        if (.not. depends(body, var)) then
            call constant_term(a, body, s, ok, why)
            return
        end if
        ratio = hypergeometric_ratio(body, var, hypergeometric, reason)
        if (.not. hypergeometric) ratio = simplified(engine, &
            shift_gamma(engine, subs(body, var, var + 1), var)/body)
        if (.not. depends(ratio, var)) then
            call geometric(a, engine, body, var, lower, ratio, s, ok, why)
            return
        end if
        x = simplified(engine, ratio*(var + 1))
        if (.not. depends(x, var)) then
            call exponential(a, engine, body, var, lower, x, s, ok, why)
            if (ok) return
        end if
        call polylogarithm(a, engine, body, var, lower, ratio, s, ok, why)
        if (ok) return
        call rational(a, engine, body, var, lower, s, ok, reason)
        if (ok) return
        call gosper_tail(a, engine, body, var, lower, s, ok, gosper_why)
        if (ok) return
        reason = reason//"; Gosper: "//gosper_why
        call divergent(a, engine, body, var, s, ok, why)
        if (ok) return
        why = "no rule applies: "//reason//"; "//why
    end function infinite_sum

    subroutine constant_term(a, c, s, ok, why)
        type(arena_t), target, intent(inout) :: a
        type(expr_t), intent(in) :: c
        type(expr_t), intent(out) :: s
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        real(8) :: v
        logical :: known

        call sign_of(c, v, known)
        ok = known
        why = ""
        s = num(a, 0)
        if (.not. known) then
            why = "the constant term has no known sign"
        else if (v > 0) then
            s = oo_expr(a)
        else if (v < 0) then
            s = -oo_expr(a)
        end if
    end subroutine constant_term

    subroutine geometric(a, engine, body, var, lower, ratio, s, ok, why)
        type(arena_t), target, intent(inout) :: a
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: body, var, lower, ratio
        type(expr_t), intent(out) :: s
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: first
        real(8) :: r, f
        logical :: known, first_known

        s = num(a, 0)
        ok = .false.
        call sign_of(ratio, r, known)
        if (.not. known) then
            why = "the geometric ratio has no numeric value, and the sum converges "// &
                "only for |r| < 1"
            return
        end if
        first = simplified(engine, subs(body, var, lower))
        if (abs(r) < 1) then
            s = simplified(engine, first/(1 - ratio))
            ok = .true.
            why = ""
            return
        end if
        call sign_of(first, f, first_known)
        if (first_known .and. r >= 1 .and. f /= 0) then
            s = oo_expr(a)
            if (f < 0) s = -oo_expr(a)
            ok = .true.
            why = ""
            return
        end if
        why = "geometric ratio with |r| >= 1 and alternating or unknown terms: the sum diverges"
    end subroutine geometric

    subroutine exponential(a, engine, body, var, lower, x, s, ok, why)
        type(arena_t), target, intent(inout) :: a
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: body, var, lower, x
        type(expr_t), intent(out) :: s
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: c
        integer(int64) :: lo, j

        s = num(a, 0)
        ok = .false.
        why = "the exponential series needs an integer lower bound from 0 to "// &
            "10000"
        if (.not. integer_value(lower, lo)) return
        if (lo < 0 .or. lo > max_offset) return
        c = simplified(engine, body*gamma(var + 1)/x**var)
        if (depends(c, var)) c = simplified(engine, body*func("factorial", [var])/x**var)
        if (depends(c, var)) then
            why = "the ratio is x/(k + 1) but the term is not c*x**k/k!"
            return
        end if
        s = c*exp(x)
        do j = 0, lo - 1
            s = s - subs(body, var, num(a, j))
        end do
        s = simplified(engine, s)
        ok = .true.
        why = ""
    end subroutine exponential

    subroutine rational(a, engine, body, var, lower, s, ok, why)
        type(arena_t), target, intent(inout) :: a
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: body, var, lower
        type(expr_t), intent(out) :: s
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: fractions, term, coefficient, offset, tail, gap
        type(expr_t), allocatable :: terms(:), simple_c(:), simple_b(:)
        integer(int64) :: lo, shift, power, j, d
        integer :: k, n_simple
        logical :: good, polynomial, known
        real(8) :: v

        s = num(a, 0)
        ok = .false.
        if (.not. integer_value(lower, lo)) then
            why = "the rational rule needs an integer lower bound"
            return
        end if
        call poly_apart(a, body, var, .true., fractions, good, why)
        if (.not. good) then
            why = "not a rational function of the summation variable ("//why//")"
            return
        end if
        terms = summands(fractions)
        allocate (simple_c(size(terms)), simple_b(size(terms)))
        n_simple = 0
        do k = 1, size(terms)
            call reciprocal_power(engine, terms(k), var, coefficient, offset, power, &
                polynomial, good)
            if (polynomial) then
                call divergent(a, engine, body, var, s, ok, why)
                if (.not. ok) why = "a polynomial part makes the sum diverge, "// &
                    "but its sign is not known"
                return
            end if
            if (.not. good) then
                why = "a partial fraction is not c/(k + b)**m with rational b"
                return
            end if
            if (integer_value(offset, shift)) then
                if (lo + shift < 1) then
                    why = "a term has a pole inside the summation range"
                    return
                end if
                if (lo + shift - 1 > max_offset) then
                    why = "the shifted lower bound exceeds 10000"
                    return
                end if
            end if
            if (power == 1_int64) then
                n_simple = n_simple + 1
                simple_c(n_simple) = coefficient
                simple_b(n_simple) = offset
                cycle
            end if
            if (.not. integer_value(offset, shift)) then
                why = "c/(k + b)**m with m >= 2 needs an integer b (Hurwitz zeta)"
                return
            end if
            term = zeta(a, power)
            do j = 1, lo + shift - 1
                term = term - num(a, 1)/num(a, j)**num(a, power)
            end do
            s = s + coefficient*term
        end do
        if (n_simple > 0) then
            ! Sum_k sum_i c_i/(k + b_i) converges only when the c_i cancel, and
            ! then telescopes against 1/(k + b_1) when every b_i - b_1 is an
            ! integer d: Sum_k [1/(k + b_1 + d) - 1/(k + b_1)] is
            ! -sum_{j<d} 1/(lo + b_1 + j) for d > 0, and the mirror for d < 0.
            tail = num(a, 0)
            do k = 1, n_simple
                tail = tail + simple_c(k)
            end do
            tail = simplified(engine, tail)
            if (.not. (tail == num(a, 0))) then
                call sign_of(tail, v, known)
                if (.not. known) then
                    why = "the 1/k tail has a coefficient of unknown sign"
                    return
                end if
                s = oo_expr(a)
                if (v < 0) s = -oo_expr(a)
                ok = .true.
                why = ""
                return
            end if
            do k = 2, n_simple
                gap = simplified(engine, simple_b(k) - simple_b(1))
                if (.not. integer_value(gap, d)) then
                    why = "the shifts b of the 1/(k + b) terms differ by a non-integer"
                    return
                end if
                if (abs(d) > max_offset) then
                    why = "the shifts b of the 1/(k + b) terms differ by more than 10000"
                    return
                end if
                term = num(a, 0)
                do j = 0, abs(d) - 1
                    if (d > 0) then
                        term = term - num(a, 1)/(lower + simple_b(1) + num(a, j))
                    else
                        term = term + num(a, 1)/(lower + simple_b(1) - num(a, j + 1))
                    end if
                end do
                s = s + simple_c(k)*term
            end do
        end if
        s = simplified(engine, s)
        ok = .true.
        why = ""
    end subroutine rational

    !> Divergence test: a term that tends to oo or to a nonzero number.
    !> c z**k/k**m with z = lim r(k) found from r(k) ((k+1)/k)**m free of k
    !> for some m = 1 .. 8. For a numeric z with |z| < 1, or |z| = 1 and m >= 2,
    !> or z = -1, the sum from k = lower >= 1 is c (Li_m(z) - sum_(k<lower)).
    subroutine polylogarithm(a, engine, body, var, lower, ratio, s, ok, why)
        type(arena_t), target, intent(inout) :: a
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: body, var, lower, ratio
        type(expr_t), intent(out) :: s
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: z, c
        integer(int64) :: lo, j
        integer :: m
        real(8) :: zv
        logical :: known

        s = num(a, 0)
        ok = .false.
        why = ""
        do m = 1, 8
            z = simplified(engine, ratio*((var + 1)/var)**m)
            if (.not. depends(z, var)) exit
        end do
        if (depends(z, var)) return
        c = simplified(engine, body*var**m/z**var)
        if (depends(c, var)) c = simplified(engine, body*var**m*simplified(engine, 1/z)**var)
        if (depends(c, var)) return
        call sign_of(z, zv, known)
        if (.not. known) then
            why = "the polylogarithm series converges only for |z| <= 1, and z is symbolic"
            return
        end if
        if (abs(zv) > 1.0d0 .or. (zv == 1.0d0 .and. m == 1)) then
            why = "the polylogarithm series diverges"
            return
        end if
        if (.not. integer_value(lower, lo)) return
        if (lo < 1 .or. lo > max_offset) return
        s = polylog(m, z)
        do j = 1, lo - 1
            s = s - z**num(a, j)/num(a, j)**m
        end do
        s = simplified(engine, c*s)
        ok = .true.
    end subroutine polylogarithm

    !> A hypergeometric antidifference S = R t from Gosper's algorithm sums
    !> the tail as lim_(K->oo) S(K) - S(lower) when that limit is finite.
    subroutine gosper_tail(a, engine, body, var, lower, s, ok, why)
        type(arena_t), target, intent(inout) :: a
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: body, var, lower
        type(expr_t), intent(out) :: s
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: r, antidifference
        type(limit_value_t) :: tail
        logical :: good

        s = num(a, 0)
        call gosper_antidifference(body, var, r, ok, why)
        if (.not. ok) return
        ok = .false.
        antidifference = simplified(engine, r*body)
        tail = limit_by_rules(a, antidifference, var, plus_infinity(), TWO_SIDED, good, why)
        if (.not. good) then
            why = "the limit of the antidifference is unknown ("//why//")"
            return
        end if
        if (tail%kind /= LIMIT_FINITE) then
            why = "the antidifference has no finite limit"
            return
        end if
        s = simplified(engine, tail%value - subs(antidifference, var, lower))
        ok = .true.
        why = ""
    end subroutine gosper_tail

    subroutine divergent(a, engine, body, var, s, ok, why)
        type(arena_t), target, intent(inout) :: a
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: body, var
        type(expr_t), intent(out) :: s
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(limit_value_t) :: tail
        logical :: good, known
        real(8) :: v

        s = num(a, 0)
        ok = .false.
        tail = limit_of(a, body, var, plus_infinity(), TWO_SIDED, good, why)
        if (.not. good) then
            why = "the limit of the term is unknown ("//why//")"
            return
        end if
        select case (tail%kind)
        case (LIMIT_PLUS_INF)
            s = oo_expr(a)
        case (LIMIT_FINITE)
            call sign_of(simplified(engine, tail%value), v, known)
            if (.not. known .or. v == 0) then
                why = "the term tends to zero and no convergence rule applies"
                return
            end if
            s = oo_expr(a)
            if (v < 0) s = -oo_expr(a)
        case default
            s = -oo_expr(a)
        end select
        ok = .true.
        why = ""
    end subroutine divergent

    !> c*(k + b)**(-m) with rational b and m >= 1, or a term without a negative
    !> power of a linear base (polynomial = .true.).
    subroutine reciprocal_power(engine, term, var, coefficient, offset, power, &
            polynomial, good)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: term, var
        type(expr_t), intent(out) :: coefficient, offset
        integer(int64), intent(out) :: power
        logical, intent(out) :: polynomial, good
        type(expr_t) :: factor, base, slope, rest
        integer :: k, n
        integer(int64) :: inner
        logical :: found
        type(arena_t), pointer :: a

        a => term%a
        good = .false.
        polynomial = .false.
        power = 0
        coefficient = term
        offset = term
        if (.not. depends(term, var)) then
            polynomial = .true.
            return
        end if
        n = 1
        if (term%kind() == NK_MUL) n = term%nargs()
        rest = num(a, 1)
        found = .false.
        do k = 1, n
            factor = term
            if (term%kind() == NK_MUL) factor = term%arg(k)
            if (.not. depends(factor, var)) then
                rest = rest*factor
                cycle
            end if
            if (factor%kind() /= NK_POW .or. found) return
            found = .true.
            if (.not. integer_value(factor%arg(2), power)) return
            power = -power
            base = factor%arg(1)
            ! (b**n)**(-1), as 1/k**2 is stored
            do while (base%kind() == NK_POW)
                if (.not. integer_value(base%arg(2), inner)) return
                power = power*inner
                base = base%arg(1)
            end do
        end do
        if (power <= 0) then
            polynomial = .true.
            return
        end if
        slope = simplified(engine, diff(base, var))
        if (depends(slope, var)) return
        offset = simplified(engine, (base - slope*var)/slope)
        if (offset%kind() /= NK_INT .and. offset%kind() /= NK_RAT) return
        coefficient = simplified(engine, rest/slope**num(a, power))
        good = .true.
    end subroutine reciprocal_power

    !> zeta(m): rational*pi**m for even m from the Bernoulli number B(m), and
    !> zeta(m) unevaluated for odd m.
    function zeta(a, m) result(z)
        type(arena_t), target, intent(inout) :: a
        integer(int64), intent(in) :: m
        type(expr_t) :: z
        type(expr_t), allocatable :: b(:)
        integer(int64) :: n, j, sign

        if (mod(m, 2_int64) /= 0) then
            z = expr_func(a, "zeta", num(a, m))
            return
        end if
        ! B(n) = -1/(n + 1) * sum_{j<n} binomial(n + 1, j) B(j); exact numbers fold.
        allocate (b(0:m))
        b(0) = num(a, 1)
        do n = 1, m
            b(n) = num(a, 0)
            do j = 0, n - 1
                b(n) = b(n) + binomial(a, n + 1, j)*b(j)
            end do
            b(n) = -b(n)/num(a, n + 1)
        end do
        sign = 1
        if (mod(m/2, 2_int64) == 0) sign = -1
        z = num(a, sign)*b(m)*(num(a, 2)*pi_expr(a))**num(a, m)/(num(a, 2)*factorial(a, m))
    end function zeta

    function binomial(a, n, k) result(c)
        type(arena_t), target, intent(inout) :: a
        integer(int64), intent(in) :: n, k
        type(expr_t) :: c
        integer(int64) :: j
        c = num(a, 1)
        do j = 1, k
            c = c*num(a, n - k + j)/num(a, j)
        end do
    end function binomial

    function factorial(a, n) result(f)
        type(arena_t), target, intent(inout) :: a
        integer(int64), intent(in) :: n
        type(expr_t) :: f
        integer(int64) :: j
        f = num(a, 1)
        do j = 2, n
            f = f*num(a, j)
        end do
    end function factorial

    function expr_func(a, name, x) result(e)
        type(arena_t), target, intent(inout) :: a
        character(*), intent(in) :: name
        type(expr_t), intent(in) :: x
        type(expr_t) :: e
        e = x
        e%id = a%func(name, [x%id])
    end function expr_func

    !> e with gamma(w) written as (w - 1)*gamma(w - 1) wherever w depends on
    !> var, so that the term ratio of k! or gamma(k + c) simplifies.
    recursive function shift_gamma(engine, e, var) result(out)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: e, var
        type(expr_t) :: out, w
        integer :: k
        integer, allocatable :: children(:)
        type(expr_t) :: child

        out = e
        if (e%nargs() == 0) return
        if (e%kind() == NK_FUNC .and. e%nargs() == 1) then
            if (chars(e%name()) == "gamma" .and. depends(e%arg(1), var)) then
                w = simplified(engine, shift_gamma(engine, e%arg(1), var) - 1)
                out = w*gamma(w)
                return
            end if
        end if
        allocate (children(e%nargs()))
        do k = 1, e%nargs()
            child = shift_gamma(engine, e%arg(k), var)
            children(k) = child%id
        end do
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
    end function shift_gamma

    function summands(e) result(terms)
        type(expr_t), intent(in) :: e
        type(expr_t), allocatable :: terms(:)
        integer :: k
        if (e%kind() /= NK_ADD) then
            terms = [e]
            return
        end if
        allocate (terms(e%nargs()))
        do k = 1, e%nargs()
            terms(k) = e%arg(k)
        end do
    end function summands

    function simplified(engine, e) result(s)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: e
        type(expr_t) :: s
        type(engine_result_t) :: r
        r = engine%simplify(e)
        s = e
        if (r%ok) s = r%value
    end function simplified

    logical function integer_value(e, v) result(yes)
        type(expr_t), intent(in) :: e
        integer(int64), intent(out) :: v
        v = 0
        yes = e%kind() == NK_INT
        if (yes) v = e%int_value()
    end function integer_value

    !> The numeric value of e, when e has no symbols.
    subroutine sign_of(e, v, known)
        type(expr_t), intent(in) :: e
        real(8), intent(out) :: v
        logical, intent(out) :: known
        character(:), allocatable :: why
        call numeric_value(e, v, known, why)
    end subroutine sign_of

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

end module fortsym_infinite_sums
