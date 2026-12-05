module fortsym_gosper
    ! Gosper's algorithm for indefinite sums of hypergeometric terms
    ! (Petkovsek, Wilf and Zeilberger, A = B, 1996, chapter 5).
    !
    ! A term t(k) is hypergeometric when r(k) = t(k+1)/t(k) is a rational
    ! function of k. Gosper's algorithm decides whether t has a hypergeometric
    ! antidifference S(k) = R(k) t(k), S(k+1) - S(k) = t(k), with R rational:
    !
    !   1. r = Z a(k)/b(k) c(k+1)/c(k) with gcd(a(k), b(k+h)) = 1 for every
    !      integer h >= 0;
    !   2. a polynomial x(k) with a(k) x(k+1) - b(k-1) x(k) = c(k), of a degree
    !      fixed by the leading coefficients (A = B, section 5.2);
    !   3. R(k) = b(k-1) x(k)/c(k).
    !
    ! Step 1 compares the irreducible factors of the numerator and the
    ! denominator of r: q(k + h) proportional to p(k) for an integer h >= 1
    ! moves p(k-1) ... p(k-h) into c. Step 2 is an exact linear system over
    ! the field of the other symbols. The identity R(k+1) r(k) - R(k) = 1 is
    ! checked as an equality of rational functions before R is returned, and
    ! a definite sum is also compared with its terms at integer values of all
    ! symbols.
    use, intrinsic :: iso_fortran_env, only: int64
    use fortsym_arena, only: NK_INT, NK_RAT, NK_SYM, NK_ADD, NK_MUL, NK_POW, NK_FUNC
    use fortsym_string, only: str_t, chars
    use fortsym_expr, only: expr_t, num, sym, func, exp, operator(+), operator(-), &
        operator(*), operator(/), operator(**), operator(==)
    use fortsym_subs, only: subs
    use fortsym_diff, only: diff
    use fortsym_eval, only: collect_free_symbols
    use fortsym_engine, only: engine_result_t
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use fortsym_poly, only: poly_together, poly_cancel, poly_factor, poly_coefficient_list, &
        poly_numerator, poly_denominator
    use fortsym_eigen, only: matrix_rref
    implicit none
    private
    public :: gosper_antidifference, gosper_sum, hypergeometric_ratio

    integer, parameter :: MAX_DEGREE = 60
    integer, parameter :: MAX_CHECK_TERMS = 40

contains

    !> sum_{k=lower}^{upper} t(k) = S(upper + 1) - S(lower) with S = R t.
    function gosper_sum(term, k, lower, upper, ok, why) result(s)
        type(expr_t), intent(in) :: term, k, lower, upper
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: s, ratio, antidifference
        type(native_engine_t) :: eng

        s = num(term%a, 0)
        eng = make_native_engine(term%a)
        call gosper_antidifference(term, k, ratio, ok, why)
        if (.not. ok) return
        ! R t first: R may have a pole where t vanishes, as (k - 2)/k times
        ! k 2**k at k = 0, and substituting before cancelling would drop S(0).
        antidifference = simplified(eng, ratio*term)
        s = simplified(eng, subs(antidifference, k, upper + 1) - subs(antidifference, k, lower))
        call spot_check(eng, term, k, lower, upper, s, ok, why)
    end function gosper_sum

    !> R(k) with S(k) = R(k) t(k) an antidifference of t, or ok = .false.
    subroutine gosper_antidifference(term, k, r_out, ok, why)
        type(expr_t), intent(in) :: term, k
        type(expr_t), intent(out) :: r_out
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(native_engine_t) :: eng
        type(expr_t) :: ratio, cancelled, numerator, denominator, a_poly, b_poly, c_poly
        type(expr_t) :: b_shifted, x_poly, residual, lambda
        type(expr_t), allocatable :: a_base(:), b_base(:)
        integer, allocatable :: a_mult(:), b_mult(:)
        type(expr_t) :: a_const, b_const
        integer :: i, j, h, m, s
        logical :: changed

        r_out = num(term%a, 0)
        eng = make_native_engine(term%a)
        ratio = term_ratio(eng, term, k, ok, why)
        if (.not. ok) return
        ratio = simplified(eng, ratio)
        call poly_cancel(term%a, ratio, cancelled, ok, why)
        if (.not. ok) then
            why = "the term ratio is not a rational function: "//why
            return
        end if
        numerator = poly_numerator(term%a, cancelled)
        denominator = poly_denominator(term%a, cancelled)
        call factor_list(eng, numerator, k, a_const, a_base, a_mult, ok, why)
        if (.not. ok) return
        call factor_list(eng, denominator, k, b_const, b_base, b_mult, ok, why)
        if (.not. ok) return

        ! Gosper's normal form: a factor p of a and q of b with q(k+h) ~ p(k).
        c_poly = num(term%a, 1)
        changed = .true.
        do while (changed)
            changed = .false.
            do i = 1, size(a_base)
                if (a_mult(i) == 0) cycle
                do j = 1, size(b_base)
                    if (b_mult(j) == 0) cycle
                    call shift_between(eng, a_base(i), b_base(j), k, h, lambda)
                    if (h < 1) cycle
                    m = min(a_mult(i), b_mult(j))
                    a_mult(i) = a_mult(i) - m
                    b_mult(j) = b_mult(j) - m
                    ! b/q**m = (b/p(k-h)**m) lambda**m with q(k) = lambda p(k-h)
                    b_const = b_const*lambda**m
                    do s = 1, h
                        c_poly = c_poly*subs(a_base(i), k, k - s)**m
                    end do
                    changed = .true.
                    if (a_mult(i) == 0) exit
                end do
            end do
        end do
        a_poly = a_const
        do i = 1, size(a_base)
            if (a_mult(i) > 0) a_poly = a_poly*a_base(i)**a_mult(i)
        end do
        b_poly = b_const
        do j = 1, size(b_base)
            if (b_mult(j) > 0) b_poly = b_poly*b_base(j)**b_mult(j)
        end do
        b_shifted = simplified(eng, subs(b_poly, k, k - 1))

        call solve_gosper_equation(eng, a_poly, b_shifted, c_poly, k, x_poly, ok, why)
        if (.not. ok) return
        r_out = simplified(eng, b_shifted*x_poly/c_poly)

        ! R must not divide by an expression in the other symbols: it vanishes
        ! for some of their values, as x - 1 in sum x**k, and the closed form
        ! is wrong there.
        call poly_together(term%a, r_out, cancelled, ok, why)
        if (ok) call factor_list(eng, poly_denominator(term%a, cancelled), k, lambda, &
            a_base, a_mult, ok, why)
        if (.not. ok) return
        if (has_symbol(lambda)) then
            ok = .false.
            why = "the antidifference divides by an expression in the other symbols, "// &
                "which may vanish"
            return
        end if

        ! R(k+1) r(k) - R(k) = 1 as rational functions.
        residual = subs(r_out, k, k + 1)*ratio - r_out - 1
        call poly_together(term%a, simplified(eng, residual), residual, ok, why)
        if (ok) call poly_cancel(term%a, residual, cancelled, ok, why)
        if (.not. ok .or. .not. (simplified(eng, cancelled) == num(term%a, 0))) then
            ok = .false.
            why = "Gosper's certificate does not satisfy R(k+1) r(k) - R(k) = 1"
            return
        end if
        ok = .true.
        why = ""
    end subroutine gosper_antidifference

    !> t(k+1)/t(k), simplified, or ok = .false. for a term that is not
    !> recognised as hypergeometric.
    function hypergeometric_ratio(term, k, ok, why) result(r)
        type(expr_t), intent(in) :: term, k
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: r
        type(native_engine_t) :: eng
        eng = make_native_engine(term%a)
        r = term_ratio(eng, term, k, ok, why)
        if (ok) r = simplified(eng, r)
    end function hypergeometric_ratio

    !> t(k+1)/t(k) for a product of powers, polynomials, factorials, gamma
    !> functions, binomials and exponentials whose arguments are linear in k
    !> with an integer slope.
    recursive function term_ratio(eng, t, k, ok, why) result(r)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: t, k
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: r, base, exponent, slope, u, n, m
        character(:), allocatable :: name
        integer :: i, s

        ok = .true.
        why = ""
        r = num(t%a, 1)
        if (.not. depends(t, k)) return
        select case (t%kind())
        case (NK_SYM)
            r = (k + 1)/k
        case (NK_ADD)
            if (.not. rational_in(t, k)) then
                ok = .false.
                why = "a sum in the term is not rational in the index"
                return
            end if
            r = subs(t, k, k + 1)/t
        case (NK_MUL)
            do i = 1, t%nargs()
                r = r*term_ratio(eng, t%arg(i), k, ok, why)
                if (.not. ok) return
            end do
        case (NK_POW)
            base = t%arg(1)
            exponent = t%arg(2)
            if (.not. depends(exponent, k)) then
                if (exponent%kind() /= NK_INT) then
                    ok = .false.
                    why = "a non-integer power of an index-dependent base"
                    return
                end if
                r = term_ratio(eng, base, k, ok, why)**exponent
            else if (.not. depends(base, k)) then
                slope = simplified(eng, diff(exponent, k))
                if (depends(slope, k)) then
                    ok = .false.
                    why = "an exponent that is not linear in the index"
                    return
                end if
                r = base**slope
            else
                ok = .false.
                why = "the index in both base and exponent"
            end if
        case (NK_FUNC)
            name = chars(t%name())
            select case (name)
            case ("factorial", "gamma")
                call integer_slope(eng, t%arg(1), k, s, ok)
                if (.not. ok) then
                    why = name//" of an argument that is not k times an integer plus a constant"
                    return
                end if
                if (name == "factorial") then
                    r = factorial_ratio(t%arg(1), s)
                else
                    r = factorial_ratio(t%arg(1) - 1, s)
                end if
            case ("binomial")
                if (t%nargs() /= 2) then
                    ok = .false.
                    why = "binomial needs two arguments"
                    return
                end if
                n = t%arg(1)
                m = t%arg(2)
                ! binomial(n, m) = n!/(m! (n - m)!)
                u = simplified(eng, n - m)
                r = ratio_of_factorial(eng, n, k, ok)
                if (ok) r = r/ratio_of_factorial(eng, m, k, ok)
                if (ok) r = r/ratio_of_factorial(eng, u, k, ok)
                if (.not. ok) why = "binomial with arguments that are not linear in the index"
            case ("exp")
                slope = simplified(eng, diff(t%arg(1), k))
                if (depends(slope, k)) then
                    ok = .false.
                    why = "exp of an argument that is not linear in the index"
                    return
                end if
                r = exp(slope)
            case default
                ok = .false.
                why = "the term contains "//name//", which is not hypergeometric"
            end select
        case default
            ok = .false.
            why = "unsupported term"
        end select
    end function term_ratio

    function ratio_of_factorial(eng, u, k, ok) result(r)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: u, k
        logical, intent(out) :: ok
        type(expr_t) :: r
        integer :: s
        r = num(u%a, 1)
        ok = .true.
        if (.not. depends(u, k)) return
        call integer_slope(eng, u, k, s, ok)
        if (ok) r = factorial_ratio(u, s)
    end function ratio_of_factorial

    !> (u + s)!/u! for an integer s: (u+1)...(u+s), or 1/(u (u-1) ... (u+s+1)).
    function factorial_ratio(u, s) result(r)
        type(expr_t), intent(in) :: u
        integer, intent(in) :: s
        type(expr_t) :: r
        integer :: i
        r = num(u%a, 1)
        if (s > 0) then
            do i = 1, s
                r = r*(u + i)
            end do
        else
            do i = 0, -s - 1
                r = r/(u - i)
            end do
        end if
    end function factorial_ratio

    subroutine integer_slope(eng, u, k, s, ok)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: u, k
        integer, intent(out) :: s
        logical, intent(out) :: ok
        type(expr_t) :: slope
        s = 0
        slope = simplified(eng, diff(u, k))
        ok = slope%kind() == NK_INT
        if (.not. ok) return
        ok = abs(slope%int_value()) <= 8_int64
        if (ok) s = int(slope%int_value())
    end subroutine integer_slope

    !> Irreducible factors of a polynomial that depend on k, with their
    !> multiplicities, and the product of the others.
    subroutine factor_list(eng, p, k, constant, bases, mults, ok, why)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: p, k
        type(expr_t), intent(out) :: constant
        type(expr_t), allocatable, intent(out) :: bases(:)
        integer, allocatable, intent(out) :: mults(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: factored, factor, exponent
        integer :: i, n

        constant = num(p%a, 1)
        allocate (bases(0), mults(0))
        if (.not. depends(p, k)) then
            constant = p
            ok = .true.
            why = ""
            return
        end if
        call poly_factor(p%a, p, factored, ok, why, primitive=.true.)
        if (.not. ok) then
            why = "cannot factor the term ratio: "//why
            return
        end if
        n = 1
        if (factored%kind() == NK_MUL) n = factored%nargs()
        do i = 1, n
            if (factored%kind() == NK_MUL) then
                factor = factored%arg(i)
            else
                factor = factored
            end if
            if (.not. depends(factor, k)) then
                constant = constant*factor
            else if (factor%kind() == NK_POW) then
                exponent = factor%arg(2)
                if (exponent%kind() /= NK_INT .or. exponent%int_value() < 1) then
                    ok = .false.
                    why = "unexpected factor of the term ratio"
                    return
                end if
                bases = [bases, factor%arg(1)]
                mults = [mults, int(exponent%int_value())]
            else
                bases = [bases, factor]
                mults = [mults, 1]
            end if
        end do
        constant = simplified(eng, constant)
        ok = .true.
    end subroutine factor_list

    !> h >= 1 with q(k + h) = lambda p(k) for a constant lambda, or h = 0.
    !> Equal degrees d in k fix h from the next-to-leading coefficients of the
    !> monic forms, h = (p_(d-1) - q_(d-1))/d, and the full identity is
    !> checked. lambda is returned as lc(q)/lc(p).
    subroutine shift_between(eng, p, q, k, h, lambda)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: p, q, k
        integer, intent(out) :: h
        type(expr_t), intent(out) :: lambda
        type(expr_t), allocatable :: cp(:), cq(:)
        type(expr_t) :: shift, difference
        character(:), allocatable :: why
        logical :: ok
        integer :: d

        h = 0
        lambda = num(p%a, 1)
        call poly_coefficient_list(p%a, p, k, cp, ok, why)
        if (.not. ok) return
        call poly_coefficient_list(q%a, q, k, cq, ok, why)
        if (.not. ok) return
        d = size(cp) - 1
        if (d < 1 .or. size(cq) - 1 /= d) return
        shift = simplified(eng, (cp(d)/cp(d + 1) - cq(d)/cq(d + 1))/d)
        if (shift%kind() /= NK_INT) return
        if (shift%int_value() < 1 .or. shift%int_value() > 1000) return
        lambda = simplified(eng, cq(d + 1)/cp(d + 1))
        difference = expanded(eng, subs(q, k, k + shift) - lambda*p)
        if (.not. (difference == num(p%a, 0))) return
        h = int(shift%int_value())
    end subroutine shift_between

    !> A polynomial x(k) with a(k) x(k+1) - b1(k) x(k) = c(k), b1(k) = b(k-1).
    subroutine solve_gosper_equation(eng, a, b1, c, k, x, ok, why)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: a, b1, c, k
        type(expr_t), intent(out) :: x
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: ca(:), cb(:), cc(:), column(:), system(:, :), reduced(:, :)
        type(expr_t), allocatable :: columns(:, :)
        type(expr_t) :: delta, lc_difference
        integer, allocatable :: pivots(:)
        integer :: da, db, dc, degree, rows, j, i, l

        x = num(k%a, 0)
        call poly_coefficient_list(k%a, expanded(eng, a), k, ca, ok, why)
        if (ok) call poly_coefficient_list(k%a, expanded(eng, b1), k, cb, ok, why)
        if (ok) call poly_coefficient_list(k%a, expanded(eng, c), k, cc, ok, why)
        if (.not. ok) then
            why = "Gosper's polynomials are not polynomials in the index: "//why
            return
        end if
        da = size(ca) - 1
        db = size(cb) - 1
        dc = size(cc) - 1
        lc_difference = simplified(eng, ca(da + 1) - cb(db + 1))
        if (da /= db .or. .not. (lc_difference == num(k%a, 0))) then
            degree = dc - max(da, db)
        else
            l = da
            degree = dc - l + 1
            if (l >= 1) then
                delta = simplified(eng, (cb(l) - ca(l))/ca(l + 1))
                if (delta%kind() == NK_INT) then
                    if (delta%int_value() >= 0 .and. delta%int_value() <= MAX_DEGREE) &
                        degree = max(degree, int(delta%int_value()))
                end if
            end if
        end if
        if (degree < 0 .or. degree > MAX_DEGREE) then
            ok = .false.
            why = "no polynomial solution of Gosper's equation: the term has no "// &
                "hypergeometric antidifference"
            return
        end if

        ! Column j holds the coefficients of a(k) (k+1)**j - b1(k) k**j.
        rows = max(da, db) + degree + 1
        rows = max(rows, dc + 1)
        allocate (columns(rows, degree + 1))
        columns = num(k%a, 0)
        do j = 0, degree
            call poly_coefficient_list(k%a, expanded(eng, a*(k + 1)**j - b1*k**j), k, &
                column, ok, why)
            if (.not. ok) return
            if (size(column) > rows) then
                ok = .false.
                why = "unexpected degree in Gosper's equation"
                return
            end if
            columns(1:size(column), j + 1) = column
        end do
        allocate (system(rows, degree + 2))
        system(:, 1:degree + 1) = columns
        system(:, degree + 2) = num(k%a, 0)
        system(1:dc + 1, degree + 2) = cc
        call matrix_rref(eng, system, reduced, pivots, ok, why)
        if (.not. ok) then
            why = "Gosper's linear system: "//why
            return
        end if
        if (any(pivots == degree + 2)) then
            ok = .false.
            why = "Gosper's equation has no polynomial solution: the term has no "// &
                "hypergeometric antidifference"
            return
        end if
        do i = 1, size(pivots)
            x = x + reduced(i, degree + 2)*k**(pivots(i) - 1)
        end do
        x = simplified(eng, x)
        if (x == num(k%a, 0)) then
            ok = .false.
            why = "Gosper's equation has only the zero solution"
            return
        end if
        ok = .true.
    end subroutine solve_gosper_equation

    !> Compare the closed form with the sum of its terms after giving every
    !> symbol a small integer value. A mismatch refuses the closed form; a
    !> comparison that cannot be made exactly leaves the certificate as the
    !> only evidence.
    subroutine spot_check(eng, term, k, lower, upper, closed, ok, why)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: term, k, lower, upper, closed
        logical, intent(inout) :: ok
        character(:), allocatable, intent(inout) :: why
        type(str_t), allocatable :: names(:)
        type(expr_t) :: t, lo, up, c, total, difference, symbol
        integer :: i, j, lo_value, up_value

        if (.not. ok) return
        call collect_free_symbols(term + lower + upper, names)
        t = expand_binomials(term)
        c = expand_binomials(closed)
        lo = lower
        up = upper
        j = 0
        do i = 1, size(names)
            symbol = sym(term%a, chars(names(i)))
            if (symbol == k) cycle
            j = j + 1
            t = subs(t, symbol, num(term%a, 3 + 2*j))
            c = subs(c, symbol, num(term%a, 3 + 2*j))
            lo = subs(lo, symbol, num(term%a, 3 + 2*j))
            up = subs(up, symbol, num(term%a, 3 + 2*j))
        end do
        lo = simplified(eng, lo)
        up = simplified(eng, up)
        if (lo%kind() /= NK_INT .or. up%kind() /= NK_INT) return
        lo_value = int(lo%int_value())
        up_value = int(up%int_value())
        if (up_value < lo_value .or. up_value - lo_value > MAX_CHECK_TERMS) return
        total = num(term%a, 0)
        do i = lo_value, up_value
            total = total + simplified(eng, subs(t, k, num(term%a, i)))
        end do
        difference = simplified(eng, simplified(eng, c) - total)
        if (difference%kind() /= NK_INT .and. difference%kind() /= NK_RAT) return
        if (.not. (difference == num(term%a, 0))) then
            ok = .false.
            why = "Gosper's closed form disagrees with the sum of its terms"
        end if
    end subroutine spot_check

    !> binomial(n, m) as n!/(m! (n - m)!), so that integer values evaluate.
    recursive function expand_binomials(e) result(out)
        type(expr_t), intent(in) :: e
        type(expr_t) :: out
        type(expr_t), allocatable :: args(:)
        type(expr_t) :: one(1)
        integer :: i
        out = e
        if (e%nargs() == 0) return
        allocate (args(e%nargs()))
        do i = 1, e%nargs()
            args(i) = expand_binomials(e%arg(i))
        end do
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
            if (chars(e%name()) == "binomial" .and. size(args) == 2) then
                one(1) = args(1)
                out = func("factorial", one)
                one(1) = args(2)
                out = out/func("factorial", one)
                one(1) = args(1) - args(2)
                out = out/func("factorial", one)
            else
                out = func(chars(e%name()), args)
            end if
        end select
    end function expand_binomials

    !> No function head or index-dependent exponent: a rational function of k.
    recursive logical function rational_in(e, k) result(yes)
        type(expr_t), intent(in) :: e, k
        type(expr_t) :: exponent
        integer :: i
        yes = .true.
        if (.not. depends(e, k)) return
        select case (e%kind())
        case (NK_FUNC)
            yes = .false.
        case (NK_POW)
            exponent = e%arg(2)
            yes = exponent%kind() == NK_INT .and. rational_in(e%arg(1), k)
        case default
            do i = 1, e%nargs()
                if (.not. rational_in(e%arg(i), k)) then
                    yes = .false.
                    return
                end if
            end do
        end select
    end function rational_in

    recursive logical function has_symbol(e) result(yes)
        type(expr_t), intent(in) :: e
        integer :: i
        yes = e%kind() == NK_SYM
        if (yes) return
        do i = 1, e%nargs()
            if (has_symbol(e%arg(i))) then
                yes = .true.
                return
            end if
        end do
    end function has_symbol

    recursive logical function depends(e, k) result(yes)
        type(expr_t), intent(in) :: e, k
        integer :: i
        yes = e == k
        if (yes) return
        do i = 1, e%nargs()
            if (depends(e%arg(i), k)) then
                yes = .true.
                return
            end if
        end do
    end function depends

    function simplified(eng, e) result(s)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: e
        type(expr_t) :: s
        type(engine_result_t) :: r
        r = eng%simplify(e)
        s = e
        if (r%ok) s = r%value
    end function simplified

    function expanded(eng, e) result(s)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: e
        type(expr_t) :: s
        type(engine_result_t) :: r
        r = eng%expand(e)
        s = simplified(eng, e)
        if (r%ok) s = simplified(eng, r%value)
    end function expanded
end module fortsym_gosper
