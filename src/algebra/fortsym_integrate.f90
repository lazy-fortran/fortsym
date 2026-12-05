module fortsym_integrate
    ! Symbolic indefinite integration, with every answer checked by
    ! differentiating it back.
    !
    ! Integration is the operation where a computer algebra system is most
    ! tempting to fake. Differentiation is mechanical, so a wrong derivative is
    ! a bug; integration is a search, so a wrong antiderivative looks exactly
    ! like a right one -- it is an expression of the correct shape, with the
    ! correct symbols in it, and only a check can tell the two apart. This
    ! module therefore has two halves that do not trust each other:
    !
    !   * a rule set that proposes a candidate antiderivative, and
    !   * a verifier that differentiates the candidate and demands that the
    !     result equal the integrand.
    !
    ! A candidate that fails the verifier is discarded and the input refused.
    ! Nothing is ever returned with a caveat, because a caveat on an integral
    ! is read as "probably right", which is the failure this module exists to
    ! avoid. The consequence is that the rule set may be sloppy in the safe
    ! direction: it can guess a form (see the quadratic denominators) and let
    ! the verifier throw the guess away.
    !
    ! What is implemented:
    !
    !   * constants in the variable, and the variable itself;
    !   * linearity: sums termwise, and constant factors pulled out;
    !   * the power rule over a linear base, including the exponent -1 case
    !     that gives a logarithm;
    !   * elementary antiderivatives with a *linear* argument f(s*v + b) --
    !     sin, cos, tan, exp, log, sqrt, sinh, cosh -- divided by the slope;
    !   * squares of sin and cos with a linear argument, via the double-angle
    !     identities;
    !   * an exponential with a constant base and a linear exponent;
    !   * exact rational functions after partial-fraction decomposition:
    !     repeated linear factors and (alpha*v + beta)/q**n for a quadratic q
    !     with numeric coefficients, by the reduction formula in n;
    !   * integration by parts for a polynomial times log(u)**n or an inverse
    !     trigonometric or hyperbolic function;
    !   * polynomials times exponentials, sines and cosines;
    !   * exp of a quadratic through erf or erfi, also times an even power of
    !     the variable;
    !   * sin, cos and exp of a linear argument over powers of the variable
    !     through Si, Ci and Ei, 1/log through li, and log(a*v + b)/v through
    !     polylog;
    !   * sqrt(q), 1/sqrt(q) and q**(-3/2) for a quadratic q with numeric
    !     coefficients, and 1/cos, 1/sin and their squares;
    !   * the substitution u = g(x) for g an argument of a function, the base
    !     of a power or a power x**d of the variable.
    !
    ! What is refused, and why:
    !
    !   * rational functions whose exact Apart result still contains a
    !     denominator of degree three or more, or a quadratic with symbolic
    !     coefficients. Hermite reduction (Bronstein, Symbolic Integration I,
    !     2005, ch. 2) and the general Rothstein--Trager logarithmic part
    !     remain outside this bounded fragment.
    !   * products of factors that both depend on the variable outside the
    !     shapes above.
    !   * a slope that is not provably nonzero. Dividing by a symbolic s is the
    !     one unsoundness the verifier cannot catch: F = f(s*v)/s differentiates
    !     back to the integrand *formally* even when s is zero, so the symbolic
    !     check would pass on an expression that is meaningless. Hence the slope
    !     must be a number the zero test can refute, not merely an unknown.
    !   * a symbolic exponent, since v**n has an antiderivative of two different
    !     shapes depending on whether n is -1, and there is no way to pick one
    !     without knowing.
    !   * definite integration. Not in scope: it needs limits, orientation and
    !     a pole analysis on the path, none of which this module has.
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use fortsym_string, only: str_t, chars
    use fortsym_arena, only: arena_t, NK_INT, NK_RAT, NK_REAL, NK_SYM, &
        NK_CONST, NK_ADD, NK_MUL, NK_POW, NK_FUNC
    use fortsym_expr, only: expr_t, num, rat, sym, is_valid, &
        operator(+), operator(-), operator(*), operator(/), operator(**), &
        operator(==), operator(/=), &
        sin, cos, tan, asin, atan, sinh, cosh, asinh, exp, log, sqrt, abs, erf, &
        pi_expr, erfi, sine_integral, cosine_integral, exponential_integral, &
        logarithmic_integral, polylog
    use fortsym_diff, only: diff
    use fortsym_subs, only: subs
    use fortsym_engine, only: engine_result_t, VERDICT_TRUE, VERDICT_FALSE
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use fortsym_eval, only: binding_t, eval_expr, collect_free_symbols
    use fortsym_poly, only: poly_apart
    implicit none
    private

    public :: integrate

    integer, parameter :: dp = real64

    ! Sample points for the numeric fallback. They sit inside (0,1) so that the
    ! arcsine and square-root integrands are real there, and none of them is a
    ! special value of any elementary function -- an identity that happens to
    ! hold at 0, 1/2 or 1 would otherwise be mistaken for one that holds
    ! everywhere.
    integer,  parameter :: N_SAMPLES = 12
    ! The second six serve integrands defined only outside (0, 1), such as
    ! 1/sqrt(x**2 - 1). They are read only when the first six give too few
    ! defined values.
    real(dp), parameter :: SAMPLES(N_SAMPLES) = [ &
        0.1234567_dp, 0.2718281_dp, 0.4142135_dp, &
        0.5671432_dp, 0.7320508_dp, 0.8660254_dp, &
        1.2345679_dp, 1.7320508_dp, 2.2360680_dp, &
        2.9876543_dp, -1.4142136_dp, -2.6457513_dp]

    ! Samples where both sides are undefined carry no information; at least
    ! this many must survive before a numeric agreement counts as evidence.
    integer, parameter :: MIN_USABLE_SAMPLES = 4

    ! The derivative and the integrand are built by different code paths, so
    ! they are compared at working precision rather than bit for bit. The
    ! tolerance is relative to the local size of the integrand.
    real(dp), parameter :: SAMPLE_TOLERANCE = 1.0e-8_dp

contains

    !> The indefinite integral of `e` with respect to the symbol `var`, or a
    !> refusal naming what stopped it. The constant of integration is omitted,
    !> as usual; the caller adds it if the context needs one.
    function integrate(a, e, var, ok, why, real_domain) result(f)
        type(arena_t), target,     intent(inout) :: a
        type(expr_t),              intent(in)    :: e, var
        logical,                   intent(out)   :: ok
        character(:), allocatable, intent(out)   :: why
        logical, optional,         intent(in)    :: real_domain
        type(expr_t)                             :: f
        type(native_engine_t) :: eng
        type(expr_t) :: integrand, candidate, apart_form
        type(engine_result_t) :: expanded
        character(:), allocatable :: reason, apart_reason
        logical :: found, good, apart_ok, use_real_domain

        ok = .false.
        why = ""
        f = num(a, 0)
        use_real_domain = .true.
        if (present(real_domain)) use_real_domain = real_domain

        if (.not. is_valid(e)) then
            why = "integrand is not a valid expression"
            return
        end if
        if (.not. is_valid(var)) then
            why = "integration variable is not a valid expression"
            return
        end if
        if (var%kind() /= NK_SYM) then
            why = "integration variable must be a symbol"
            return
        end if
        if (.not. associated(e%a, a) .or. .not. associated(var%a, a)) then
            why = "integrand and variable must live in the given arena"
            return
        end if

        eng = make_native_engine(a)

        ! Simplifying first is not cosmetic: the rules below dispatch on node
        ! kind, and an unsimplified 2*(3*x**1) is a shape none of them match
        ! even though 6*x is.
        integrand = simplified(eng, e)
        ! Put exact rational functions into partial fractions before the
        ! ordinary rules see them. This is deliberately a best-effort bridge:
        ! non-rational and unsupported rational shapes retain the original
        ! expression and are refused by the verifier-backed rule set below.
        call poly_apart(a, integrand, var, .true., apart_form, apart_ok, &
            apart_reason)
        if (apart_ok) integrand = simplified(eng, apart_form)
        ! Distribute bounded polynomial products before dispatching rules. The
        ! verifier still checks the final candidate, while the expansion
        ! exposes terms such as r*(r**2 + c) to the existing power rules.
        expanded = eng%expand(integrand)
        if (expanded%ok) integrand = expanded%value
        integrand = combine_exponential_product(eng, integrand, var)

        candidate = antiderivative(eng, integrand, var, found, reason, &
            use_real_domain)
        if (.not. found) then
            why = reason
            return
        end if

        candidate = simplified(eng, candidate)
        call verify(eng, candidate, integrand, var, good, reason)
        if (.not. good) then
            ! The rules proposed something; it did not survive. Report the
            ! refusal, not the candidate.
            why = "no verified antiderivative: "//reason
            return
        end if

        f = candidate
        ok = .true.
    end function integrate

    ! ------------------------------------------------------------- rules --

    !> Propose an antiderivative. Nothing here is trusted; `verify` decides.
    recursive function antiderivative(eng, e, v, found, why, real_domain) result(f)
        type(native_engine_t),     intent(inout) :: eng
        type(expr_t),              intent(in)    :: e, v
        logical,                   intent(out)   :: found
        character(:), allocatable, intent(out)   :: why
        logical,                   intent(in)    :: real_domain
        type(expr_t)                             :: f

        found = .false.
        why = ""
        f = num(e%a, 0)

        ! A factor free of the variable integrates to itself times the
        ! variable. This is also the base case that ends the product rule.
        if (.not. has_var(e, v)) then
            f = e*v
            found = .true.
            return
        end if

        if (e == v) then
            f = v*v*rat(e%a, 1_int64, 2_int64)
            found = .true.
            return
        end if

        select case (e%kind())
        case (NK_ADD)
            f = integrate_sum(eng, e, v, found, why, real_domain)
        case (NK_MUL)
            f = integrate_product(eng, e, v, found, why, real_domain)
        case (NK_POW)
            f = integrate_power(eng, e, v, found, why, real_domain)
        case (NK_FUNC)
            f = integrate_function(eng, e, v, found, why, real_domain)
        case default
            why = "no rule for this expression shape"
        end select
        if (.not. found .and. (e%kind() == NK_FUNC .or. e%kind() == NK_POW)) then
            f = by_parts(eng, e, v, found, real_domain)
            if (found) why = ""
        end if
        if (.not. found) f = substitution(eng, e, v, found, why, real_domain)
    end function antiderivative

    !> integral(F(g(x))*g'(x)) = integral(F(u)) at u = g(x), for g an
    !> argument of a function or the base of a power in e: x*exp(x**2),
    !> 2*x/(x**2 + 1), cos(x)*sin(x)**3. e/g' must be free of x once g is
    !> written u. The depth bound stops a chain of substitutions.
    recursive function substitution(eng, e, v, found, why, real_domain) result(f)
        type(native_engine_t),     intent(inout) :: eng
        type(expr_t),              intent(in)    :: e, v
        logical,                   intent(out)   :: found
        character(:), allocatable, intent(inout) :: why
        logical,                   intent(in)    :: real_domain
        type(expr_t)                             :: f
        integer, parameter :: max_depth = 3
        integer, save :: depth = 0
        type(expr_t), allocatable :: candidates(:)
        type(expr_t) :: u, slope, rest, inner, exponent
        character(:), allocatable :: reason
        integer :: k

        found = .false.
        f = num(e%a, 0)
        if (depth >= max_depth) return
        allocate (candidates(0))
        call inner_functions(e, v, candidates)
        depth = depth + 1
        u = sym(e%a, "u_substitution_"//itoa(depth))
        do k = 1, size(candidates)
            slope = simplified(eng, diff(candidates(k), v))
            ! Dividing by g' needs g' not identically zero. A parameter could
            ! make it so, as y in sin(y*x), and such a slope is skipped.
            if (slope == num(e%a, 0) .or. has_other_symbol(slope, v)) cycle
            rest = simplified(eng, subs(simplified(eng, e/slope), candidates(k), u))
            ! x**4 is not structurally (x**2)**2, so a power candidate v**d is
            ! also tried as v = u**(1/d). The verifier rejects a wrong branch.
            if (has_var(rest, v) .and. candidates(k)%kind() == NK_POW) then
                if (candidates(k)%arg(1) == v) then
                    exponent = candidates(k)%arg(2)
                    rest = simplified(eng, subs(simplified(eng, e/slope), v, &
                        u**(1/exponent)))
                end if
            end if
            if (has_var(rest, v)) cycle
            inner = antiderivative(eng, rest, u, found, reason, real_domain)
            if (found) then
                f = subs(inner, u, candidates(k))
                why = ""
                exit
            end if
        end do
        depth = depth - 1
    end function substitution

    !> Arguments of functions and bases of powers in e that depend on v,
    !> largest first, without duplicates and without v itself.
    recursive subroutine inner_functions(e, v, list)
        type(expr_t), intent(in) :: e, v
        type(expr_t), allocatable, intent(inout) :: list(:)
        type(expr_t) :: g, exponent, power
        integer :: k, n, d
        if (.not. has_var(e, v)) return
        g = e
        if (e%kind() == NK_FUNC .and. e%nargs() == 1) then
            g = e%arg(1)
        else if (e%kind() == NK_POW) then
            g = e%arg(1)
        end if
        if ((e%kind() == NK_FUNC .or. e%kind() == NK_POW) .and. .not. (g == v)) then
            if (.not. any_equal(list, g)) list = [list, g]
        end if
        ! The function itself, as log(x) in log(x)/x.
        if (e%kind() == NK_FUNC) then
            if (.not. any_equal(list, e)) list = [list, e]
        end if
        ! v**d for each divisor d of n in v**n, as u = x**2 in x/(x**4 + 1).
        if (e%kind() == NK_POW .and. g == v) then
            exponent = e%arg(2)
            if (exponent%kind() == NK_INT) then
                n = int(min(abs(exponent%int_value()), 64_int64))
                do d = 2, n
                    if (mod(n, d) /= 0) cycle
                    power = v**d
                    if (.not. any_equal(list, power)) list = [list, power]
                end do
            end if
        end if
        do k = 1, e%nargs()
            call inner_functions(e%arg(k), v, list)
        end do
    end subroutine inner_functions

    recursive logical function has_other_symbol(e, v) result(yes)
        type(expr_t), intent(in) :: e, v
        integer :: k
        yes = e%kind() == NK_SYM .and. .not. (e == v)
        if (yes) return
        do k = 1, e%nargs()
            if (has_other_symbol(e%arg(k), v)) then
                yes = .true.
                return
            end if
        end do
    end function has_other_symbol

    logical function any_equal(list, e) result(yes)
        type(expr_t), intent(in) :: list(:), e
        integer :: k
        yes = .false.
        do k = 1, size(list)
            if (list(k) == e) then
                yes = .true.
                return
            end if
        end do
    end function any_equal


    !> Linearity over a sum: every term must integrate, or the sum does not.
    !> Returning the terms that worked and dropping the rest would produce an
    !> expression that is wrong by exactly the terms that are missing.
    recursive function integrate_sum(eng, e, v, found, why, real_domain) result(f)
        type(native_engine_t),     intent(inout) :: eng
        type(expr_t),              intent(in)    :: e, v
        logical,                   intent(out)   :: found
        character(:), allocatable, intent(out)   :: why
        logical,                   intent(in)    :: real_domain
        type(expr_t)                             :: f
        type(expr_t) :: piece
        character(:), allocatable :: reason
        logical :: term_ok
        integer :: k

        found = .false.
        why = ""
        f = num(e%a, 0)

        do k = 1, e%nargs()
            piece = antiderivative(eng, e%arg(k), v, term_ok, reason, &
                real_domain)
            if (.not. term_ok) then
                why = "term "//itoa(k)//" of the sum: "//reason
                return
            end if
            if (k == 1) then
                f = piece
            else
                f = f + piece
            end if
        end do

        found = .true.
    end function integrate_sum

    !> Constant multiples come out of the integral. Products of exponentials
    !> are combined into one exponential before applying the ordinary rule;
    !> other products of variable-dependent factors still need parts or a
    !> substitution and are refused rather than approximated.
    recursive function integrate_product(eng, e, v, found, why, real_domain) result(f)
        type(native_engine_t),     intent(inout) :: eng
        type(expr_t),              intent(in)    :: e, v
        logical,                   intent(out)   :: found
        character(:), allocatable, intent(out)   :: why
        logical,                   intent(in)    :: real_domain
        type(expr_t)                             :: f
        type(expr_t) :: coefficient, active, inner, exponent
        character(:), allocatable :: reason
        logical :: all_exponential, inner_ok
        integer :: k, n_active

        found = .false.
        why = ""
        f = num(e%a, 0)

        coefficient = num(e%a, 1)
        active = num(e%a, 1)
        exponent = num(e%a, 0)
        all_exponential = .true.
        n_active = 0

        do k = 1, e%nargs()
            call collect_product_factor(e%arg(k), v, coefficient, exponent, &
                active, n_active, all_exponential)
        end do

        if (n_active > 1) then
            if (.not. all_exponential) then
                f = polynomial_times_exponential(eng, e, v, found)
                if (found) return
                f = exp_trig_polynomial(eng, e, v, found, real_domain)
                if (found) return
                f = by_parts(eng, e, v, found, real_domain)
                if (found) return
                f = linear_over_quadratic(eng, e, v, found, real_domain)
                if (found) return
                f = gaussian_moment(eng, e, v, found, real_domain)
                if (found) return
                f = special_quotient(eng, e, v, found, real_domain)
                if (found) return
                why = "product of "//itoa(n_active)// &
                    " factors that all depend on the variable: "// &
                    "no rule for parts or substitution"
                return
            end if
            active = exp(simplified(eng, exponent))
        end if

        inner = antiderivative(eng, active, v, inner_ok, reason, real_domain)
        if (.not. inner_ok) then
            why = reason
            return
        end if

        f = coefficient*inner
        found = .true.
    end function integrate_product

    !> Repeated integration by parts for P(v)*exp(b*v + c) with P a
    !> polynomial and b a nonzero number:
    !>   exp(b*v + c) * sum_k (-1)**k P^(k)(v) / b**(k+1).
    !> The polynomial is recognised by differentiating it to zero within a
    !> bounded degree; the verifier still checks the candidate.
    function polynomial_times_exponential(eng, e, v, found) result(f)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t),          intent(in)    :: e, v
        logical,               intent(out)   :: found
        type(expr_t)                         :: f
        integer, parameter :: MAX_DEGREE = 32
        type(expr_t) :: coefficient, polynomial, exponent, slope, offset
        type(expr_t) :: derivative, total, power
        type(engine_result_t) :: verdict
        integer :: k, n_exponential
        logical :: linear

        found = .false.
        f = num(e%a, 0)
        coefficient = num(e%a, 1)
        polynomial = num(e%a, 1)
        exponent = num(e%a, 0)
        n_exponential = 0
        call split_exponential(e, v, coefficient, polynomial, exponent, &
            n_exponential)
        if (n_exponential == 0) return
        call linear_in(eng, simplified(eng, exponent), v, slope, offset, linear)
        if (.not. linear) return

        derivative = simplified(eng, polynomial)
        total = num(e%a, 0)
        power = num(e%a, 1)/slope
        do k = 0, MAX_DEGREE
            verdict = eng%zero_test(derivative)
            if (verdict%verdict == VERDICT_TRUE) then
                f = coefficient*exp(simplified(eng, exponent))*total
                found = .true.
                return
            end if
            total = total + power*derivative
            power = -power/slope
            derivative = simplified(eng, diff(derivative, v))
        end do
    end function polynomial_times_exponential

    !> A product of a monomial x**n, exponentials of linear arguments and
    !> sines and cosines of linear arguments. The trigonometric factors are
    !> turned into a sum of single sin(b*x + d) and cos(b*x + d) by the
    !> product-to-sum identities. The antiderivatives of
    !> exp(a*x)*(p*cos(b*x + d) + q*sin(b*x + d)) stay in that span, with
    !> (p, q) mapped by M = [[a, -b], [b, a]]/(a**2 + b**2), so repeated
    !> integration by parts gives
    !>     integral(x**n*exp(a*x)*T) = sum_k (-1)**k n!/(n - k)! x**(n - k)
    !>                                 exp(a*x)*(M**(k + 1) (p, q)).(C, S).
    !> A product whose polynomial part is a sum is expanded first.
    recursive function exp_trig_polynomial(eng, e, v, found, real_domain) result(f)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t),          intent(in)    :: e, v
        logical,               intent(out)   :: found
        logical,               intent(in)    :: real_domain
        type(expr_t)                         :: f
        integer, parameter :: max_terms = 64
        type(expr_t) :: coefficient, rate, factor, base, slope, offset, expanded, power
        type(expr_t) :: weight(max_terms), frequency(max_terms), phase(max_terms)
        integer :: kind(max_terms)
        type(expr_t) :: inner
        integer :: k, j, n, m, count, factor_kind
        logical :: linear, ok_inner
        character(:), allocatable :: reason
        type(engine_result_t) :: r

        found = .false.
        f = num(e%a, 0)
        coefficient = num(e%a, 1)
        rate = num(e%a, 0)
        n = 0
        count = 1
        weight(1) = num(e%a, 1)
        frequency(1) = num(e%a, 0)
        phase(1) = num(e%a, 0)
        kind(1) = 0
        do k = 1, e%nargs()
            factor = e%arg(k)
            if (.not. has_var(factor, v)) then
                coefficient = coefficient*factor
                cycle
            end if
            m = 1
            base = factor
            if (factor%kind() == NK_POW) then
                power = factor%arg(2)
                if (power%kind() /= NK_INT) return
                m = int(power%int_value())
                base = factor%arg(1)
                ! exp(u)**m = exp(m*u) for every integer m, 1/exp(-x) included.
                if (m < 1 .and. .not. is_exp(base)) return
            end if
            if (base == v) then
                n = n + m
                cycle
            end if
            if (base%kind() == NK_ADD) then
                ! (x + 1)*sin(x): expand and integrate term by term.
                r = eng%expand(e)
                if (.not. r%ok) return
                expanded = r%value
                if (expanded%kind() /= NK_ADD) return
                inner = antiderivative(eng, expanded, v, ok_inner, reason, real_domain)
                found = ok_inner
                if (found) f = inner
                return
            end if
            if (base%kind() /= NK_FUNC .or. base%nargs() /= 1) return
            call linear_in(eng, base%arg(1), v, slope, offset, linear)
            if (.not. linear) return
            select case (chars(base%name()))
            case ("exp")
                rate = rate + m*slope
                coefficient = coefficient*exp(m*offset)
                cycle
            case ("cos")
                factor_kind = 1
            case ("sin")
                factor_kind = 2
            case default
                return
            end select
            do j = 1, m
                call multiply_trig(weight, frequency, phase, kind, count, &
                    factor_kind, slope, offset, found)
                if (.not. found) return
            end do
            found = .false.
        end do
        rate = simplified(eng, rate)
        do k = 1, count
            f = f + weight(k)*exp_trig_monomial(eng, v, n, rate, &
                simplified(eng, frequency(k)), simplified(eng, phase(k)), kind(k))
        end do
        f = simplified(eng, coefficient*f)
        found = .true.
    end function exp_trig_polynomial

    !> Multiplies the sum of weight*T(frequency*x + phase) by one factor
    !> cos (kind 1) or sin (kind 2) of slope*x + offset.
    subroutine multiply_trig(weight, frequency, phase, kind, count, factor_kind, &
            slope, offset, ok)
        type(expr_t), intent(inout) :: weight(:), frequency(:), phase(:)
        integer, intent(inout) :: kind(:), count
        integer, intent(in) :: factor_kind
        type(expr_t), intent(in) :: slope, offset
        logical, intent(out) :: ok
        type(expr_t) :: w(size(weight)), b(size(weight)), d(size(weight))
        integer :: t(size(weight)), k, n

        ok = .false.
        n = 0
        do k = 1, count
            if (n + 2 > size(weight)) return
            if (kind(k) == 0) then
                n = n + 1
                w(n) = weight(k)
                b(n) = slope
                d(n) = offset
                t(n) = factor_kind
                cycle
            end if
            ! u = frequency*x + phase, v = slope*x + offset
            w(n + 1) = weight(k)/2
            w(n + 2) = weight(k)/2
            b(n + 1) = frequency(k) - slope
            d(n + 1) = phase(k) - offset
            b(n + 2) = frequency(k) + slope
            d(n + 2) = phase(k) + offset
            if (kind(k) == 1 .and. factor_kind == 1) then
                t(n + 1:n + 2) = 1                       ! cos u cos v
            else if (kind(k) == 2 .and. factor_kind == 2) then
                t(n + 1:n + 2) = 1                       ! sin u sin v
                w(n + 2) = -w(n + 2)
            else if (kind(k) == 2) then
                t(n + 1:n + 2) = 2                       ! sin u cos v
            else
                t(n + 1:n + 2) = 2                       ! cos u sin v
                w(n + 1) = -w(n + 1)
            end if
            n = n + 2
        end do
        weight(:n) = w(:n)
        frequency(:n) = b(:n)
        phase(:n) = d(:n)
        kind(:n) = t(:n)
        count = n
        ok = .true.
    end subroutine multiply_trig

    !> integral(x**n*exp(a*x)*T(b*x + d)) with T = 1 (kind 0), cos or sin.
    function exp_trig_monomial(eng, v, n, a, b, d, kind) result(f)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: v, a, b, d
        integer, intent(in) :: n, kind
        type(expr_t) :: f
        type(expr_t) :: p, q, next_p, next_q, r, c, s, falling, x_power
        integer :: k
        logical :: constant_trig

        constant_trig = b == num(v%a, 0)
        if (constant_trig) then
            ! T(d) is a constant factor.
            c = num(v%a, 1)
            if (kind == 1) c = cos(d)
            if (kind == 2) c = sin(d)
            if (a == num(v%a, 0)) then
                f = c*v**(n + 1)/(n + 1)
                return
            end if
            p = c
            q = num(v%a, 0)
            c = num(v%a, 1)
            s = num(v%a, 0)
        else
            c = cos(b*v + d)
            s = sin(b*v + d)
            p = num(v%a, 0)
            q = num(v%a, 0)
            if (kind == 1) p = num(v%a, 1)
            if (kind == 2) q = num(v%a, 1)
        end if
        r = simplified(eng, a**2 + b**2)
        f = num(v%a, 0)
        falling = num(v%a, 1)
        do k = 0, n
            next_p = simplified(eng, (a*p - b*q)/r)
            next_q = simplified(eng, (b*p + a*q)/r)
            p = next_p
            q = next_q
            x_power = num(v%a, 1)
            if (n - k > 0) x_power = v**(n - k)
            f = f + (-1)**k*falling*x_power*(p*c + q*s)
            falling = falling*(n - k)
        end do
        f = exp(a*v)*f
    end function exp_trig_monomial

    !> Integration by parts, P*L = Q*L - integral(Q*L') with Q = integral(P),
    !> for a polynomial P (or 1) and L one of log(u)**n with a natural n or an
    !> inverse trigonometric or hyperbolic function. L' is algebraic in v or
    !> carries log(u)**(n-1), so the remaining integral is simpler. A rational
    !> remainder goes through partial fractions first.
    recursive function by_parts(eng, e, v, found, real_domain) result(f)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t),          intent(in)    :: e, v
        logical,               intent(out)   :: found
        logical,               intent(in)    :: real_domain
        type(expr_t)                         :: f
        integer, parameter :: max_depth = 6
        integer, save :: depth = 0
        type(expr_t), allocatable :: factors(:)
        type(expr_t) :: polynomial, part, factor, q, rest, apart_form
        type(engine_result_t) :: expanded
        character(:), allocatable :: reason
        integer :: k, n_parts
        logical :: apart_ok

        found = .false.
        f = num(e%a, 0)
        if (depth >= max_depth) return
        if (e%kind() == NK_MUL) then
            allocate (factors(e%nargs()))
            do k = 1, e%nargs()
                factors(k) = e%arg(k)
            end do
        else
            factors = [e]
        end if
        polynomial = num(e%a, 1)
        n_parts = 0
        do k = 1, size(factors)
            factor = factors(k)
            if (parts_factor(factor, v)) then
                n_parts = n_parts + 1
                part = factor
                cycle
            end if
            if (has_trig_or_exp(factor, v)) return
            ! Only a polynomial: P = 1/x would turn log(x)/x into itself.
            if (.not. polynomial_factor(factor, v)) return
            polynomial = polynomial*factor
        end do
        if (n_parts /= 1) return
        depth = depth + 1
        q = antiderivative(eng, polynomial, v, found, reason, real_domain)
        if (found) then
            rest = simplified(eng, q*diff(part, v))
            call poly_apart(e%a, rest, v, .true., apart_form, apart_ok, reason)
            if (apart_ok) rest = simplified(eng, apart_form)
            expanded = eng%expand(rest)
            if (expanded%ok) rest = expanded%value
            rest = antiderivative(eng, rest, v, found, reason, real_domain)
            if (found) f = simplified(eng, q*part + distribute(eng, num(e%a, -1), rest))
        end if
        depth = depth - 1
    end function by_parts

    !> exp(c2*v**2 + c1*v + c0) with numeric c2 /= 0, by completing the square:
    !>   sqrt(pi/(-c2))/2 exp(c0 - c1**2/(4 c2)) erf(sqrt(-c2) (v + c1/(2 c2)))
    !> for c2 < 0, and erfi with sqrt(c2) in place of sqrt(-c2) for c2 > 0.
    function gaussian(eng, exponent, v, found) result(f)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t),          intent(in)    :: exponent, v
        logical,               intent(out)   :: found
        type(expr_t)                         :: f
        type(expr_t) :: c2, c1, c0, root
        real(dp) :: v2, v1, v0
        logical :: quadratic, n2, n1, n0
        found = .false.
        f = num(v%a, 0)
        call quadratic_in(eng, exponent, v, c2, c1, c0, quadratic)
        if (.not. quadratic) return
        call number_of(c2, v2, n2)
        call number_of(c1, v1, n1)
        call number_of(c0, v0, n0)
        if (.not. (n2 .and. n1 .and. n0) .or. v2 == 0.0_dp) return
        if (v2 < 0.0_dp) then
            root = simplified(eng, sqrt(-c2))
            f = sqrt(pi_expr(v%a))/(2*root)*exp(simplified(eng, c0 - c1*c1/(4*c2)))* &
                erf(distribute(eng, root, simplified(eng, v + c1/(2*c2))))
        else
            root = simplified(eng, sqrt(c2))
            f = sqrt(pi_expr(v%a))/(2*root)*exp(simplified(eng, c0 - c1*c1/(4*c2)))* &
                erfi(distribute(eng, root, simplified(eng, v + c1/(2*c2))))
        end if
        found = .true.
    end function gaussian

    !> c v**n exp(c2 v**2 + c0) for even n >= 2 and numeric c2 < 0, by the
    !> parts reduction
    !>   integral(v**n e) = v**(n-1) e/(2 c2) - (n-1)/(2 c2) integral(v**(n-2) e).
    !> Odd n reach the substitution u = v**2 instead.
    recursive function gaussian_moment(eng, e, v, found, real_domain) result(f)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t),          intent(in)    :: e, v
        logical,               intent(out)   :: found
        logical,               intent(in)    :: real_domain
        type(expr_t)                         :: f
        type(expr_t) :: coefficient, gauss, factor, exponent, c2, c1, c0, rest
        character(:), allocatable :: reason
        real(dp) :: v2, v1
        logical :: quadratic, n2, n1, have_gauss
        integer :: k, n
        found = .false.
        f = num(e%a, 0)
        if (e%kind() /= NK_MUL) return
        coefficient = num(e%a, 1)
        have_gauss = .false.
        n = 0
        do k = 1, e%nargs()
            factor = e%arg(k)
            if (.not. has_var(factor, v)) then
                coefficient = coefficient*factor
            else if (factor == v) then
                n = n + 1
            else if (factor%kind() == NK_POW) then
                exponent = factor%arg(2)
                if (.not. (factor%arg(1) == v) .or. exponent%kind() /= NK_INT) return
                if (exponent%int_value() < 1 .or. exponent%int_value() > 64) return
                n = n + int(exponent%int_value())
            else if (is_exp(factor) .and. .not. have_gauss) then
                gauss = factor
                have_gauss = .true.
            else
                return
            end if
        end do
        if (.not. have_gauss .or. n < 2 .or. mod(n, 2) /= 0) return
        call quadratic_in(eng, gauss%arg(1), v, c2, c1, c0, quadratic)
        if (.not. quadratic) return
        call number_of(c2, v2, n2)
        call number_of(c1, v1, n1)
        if (.not. (n2 .and. n1) .or. v2 >= 0.0_dp .or. v1 /= 0.0_dp) return
        if (n == 2) then
            rest = gaussian(eng, gauss%arg(1), v, found)
        else
            rest = antiderivative(eng, simplified(eng, v**(n - 2)*gauss), v, found, &
                reason, real_domain)
        end if
        if (.not. found) return
        f = simplified(eng, coefficient*(v**(n - 1)*gauss/(2*c2) - (n - 1)/(2*c2)*rest))
    end function gaussian_moment

    !> q**p for a quadratic q = c2*v**2 + c1*v + c0 with numeric coefficients,
    !> D = c1**2 - 4 c2 c0 /= 0 and q' = 2 c2 v + c1:
    !>   integral(q**(-1/2)) = asinh(q'/sqrt(-D))/sqrt(c2)           (c2 > 0, D < 0),
    !>                       = log|q' + 2 sqrt(c2) sqrt(q)|/sqrt(c2) (c2 > 0, D > 0),
    !>   integral(q**(1/2))  = q' sqrt(q)/(4 c2) - D/(8 c2) integral(q**(-1/2)),
    !>   integral(q**(-3/2)) = -2 q'/(D sqrt(q)).
    !> c2 < 0 with q**(-1/2) is the arcsine of integrate_quadratic.
    recursive function root_of_quadratic(eng, q, p, v, found, real_domain) result(f)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t),          intent(in)    :: q, p, v
        logical,               intent(out)   :: found
        logical,               intent(in)    :: real_domain
        type(expr_t)                         :: f
        type(expr_t) :: c2, c1, c0, d, qp, inverse
        character(:), allocatable :: reason
        real(dp) :: v2, v1, v0, disc
        logical :: quadratic, n2, n1, n0, recognised
        found = .false.
        f = num(v%a, 0)
        call quadratic_in(eng, q, v, c2, c1, c0, quadratic)
        if (.not. quadratic) return
        call number_of(c2, v2, n2)
        call number_of(c1, v1, n1)
        call number_of(c0, v0, n0)
        if (.not. (n2 .and. n1 .and. n0) .or. v2 == 0.0_dp) return
        d = simplified(eng, c1*c1 - 4*c2*c0)
        if (d == num(v%a, 0)) return
        call number_of(d, disc, n0)
        if (.not. n0) return
        qp = 2*c2*v + c1
        if (exponent_equals(p, -3_int64, 2_int64)) then
            f = simplified(eng, -2*qp/(d*sqrt(q)))
            found = .true.
        else if (exponent_equals(p, -1_int64, 2_int64)) then
            if (v2 < 0.0_dp) then
                f = integrate_quadratic(eng, q, .false., v, found, recognised, reason)
            else if (disc < 0.0_dp) then
                f = asinh(distribute(eng, 1/simplified(eng, sqrt(-d)), qp))/ &
                    simplified(eng, sqrt(c2))
                found = .true.
            else
                if (real_domain) then
                    f = log(abs(qp + 2*sqrt(c2)*sqrt(q)))/simplified(eng, sqrt(c2))
                else
                    f = log(qp + 2*sqrt(c2)*sqrt(q))/simplified(eng, sqrt(c2))
                end if
                found = .true.
            end if
        else if (exponent_equals(p, 1_int64, 2_int64)) then
            inverse = root_of_quadratic(eng, q, rat(v%a, -1_int64, 2_int64), v, found, &
                real_domain)
            if (found) f = simplified(eng, qp*sqrt(q)/(4*c2)) + &
                distribute(eng, simplified(eng, -d/(8*c2)), inverse)
        end if
    end function root_of_quadratic

    !> 1/cos(u), 1/sin(u) and their squares for u = s*v + b:
    !>   integral(1/cos(u)) = (log(sin(u) + 1) - log(sin(u) - 1))/(2 s),
    !>   integral(1/sin(u)) = (log(cos(u) - 1) - log(cos(u) + 1))/(2 s),
    !>   integral(1/cos(u)**2) = tan(u)/s,
    !>   integral(1/sin(u)**2) = -cos(u)/(s sin(u)),
    !> with absolute values in the logarithms in the real domain.
    function reciprocal_trig(eng, base, expo, v, found, real_domain) result(f)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t),          intent(in)    :: base, expo, v
        logical,               intent(out)   :: found
        logical,               intent(in)    :: real_domain
        type(expr_t)                         :: f
        type(expr_t) :: u, slope, offset, w
        character(:), allocatable :: name
        logical :: linear
        found = .false.
        f = num(v%a, 0)
        if (base%kind() /= NK_FUNC .or. base%nargs() /= 1) return
        name = chars(base%name())
        if (name /= "sin" .and. name /= "cos") return
        if (expo%int_value() /= -1 .and. expo%int_value() /= -2) return
        u = base%arg(1)
        call linear_in(eng, u, v, slope, offset, linear)
        if (.not. linear) return
        if (expo%int_value() == -2) then
            if (name == "cos") then
                f = tan(u)/slope
            else
                f = -cos(u)/(slope*sin(u))
            end if
        else
            if (name == "cos") then
                w = sin(u)
            else
                w = cos(u)
            end if
            if (real_domain) then
                f = (log(abs(w + 1)) - log(abs(w - 1)))/(2*slope)
            else
                f = (log(w + 1) - log(w - 1))/(2*slope)
            end if
            if (name == "sin") f = -f
        end if
        found = .true.
    end function reciprocal_trig

    !> F(a*v + b)/v**n for F = exp, sin, cos with numeric a /= 0 and constant b,
    !> and log(a*v + b)/v with numeric a and b > 0. For n = 1
    !>   exp(a v + b)/v -> exp(b) Ei(a v),
    !>   sin(a v + b)/v -> cos(b) Si(a v) + sin(b) Ci(a v),
    !>   cos(a v + b)/v -> cos(b) Ci(a v) - sin(b) Si(a v),
    !>   log(a v + b)/v -> log(b) log(v) - Li_2(-a v/b),
    !> with a > 0 arranged by the parity of sin and cos so that Ci stays real
    !> for v > 0. For n >= 2, by parts,
    !>   integral(F v**(-n)) = -F v**(1-n)/(n-1) + a/(n-1) integral(F' v**(1-n)).
    recursive function special_quotient(eng, e, v, found, real_domain) result(f)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t),          intent(in)    :: e, v
        logical,               intent(out)   :: found
        logical,               intent(in)    :: real_domain
        type(expr_t)                         :: f
        type(expr_t) :: coefficient, func, factor, exponent, a, b, au, derivative, rest
        character(:), allocatable :: name, reason
        real(dp) :: a_value, b_value
        logical :: have_func, linear, numeric_a, numeric_b
        integer :: k, n
        found = .false.
        f = num(e%a, 0)
        if (e%kind() /= NK_MUL) return
        coefficient = num(e%a, 1)
        have_func = .false.
        n = 0
        do k = 1, e%nargs()
            factor = e%arg(k)
            if (.not. has_var(factor, v)) then
                coefficient = coefficient*factor
            else if (factor%kind() == NK_POW .and. n == 0) then
                exponent = factor%arg(2)
                if (.not. (factor%arg(1) == v) .or. exponent%kind() /= NK_INT) return
                if (exponent%int_value() > -1 .or. exponent%int_value() < -32) return
                n = int(-exponent%int_value())
            else if (factor%kind() == NK_FUNC .and. .not. have_func) then
                if (factor%nargs() /= 1) return
                func = factor
                have_func = .true.
            else
                return
            end if
        end do
        if (.not. have_func .or. n == 0) return
        name = chars(func%name())
        call linear_in(eng, func%arg(1), v, a, b, linear)
        if (.not. linear .or. has_other_symbol(a, v)) return
        call number_of(a, a_value, numeric_a)
        if (.not. numeric_a .or. a_value == 0.0_dp) return
        if (name == "log") then
            if (n /= 1) return
            call number_of(b, b_value, numeric_b)
            if (.not. numeric_b .or. b_value <= 0.0_dp) return
            if (real_domain) then
                f = log(b)*log(abs(v))
            else
                f = log(b)*log(v)
            end if
            f = simplified(eng, coefficient*(f - polylog(2, simplified(eng, -a*v/b))))
            found = .true.
            return
        end if
        if (name /= "exp" .and. name /= "sin" .and. name /= "cos") return
        if (n >= 2) then
            select case (name)
            case ("exp");  derivative = func
            case ("sin");  derivative = cos(func%arg(1))
            case ("cos");  derivative = -sin(func%arg(1))
            end select
            rest = antiderivative(eng, simplified(eng, derivative*v**(1 - n)), v, found, &
                reason, real_domain)
            if (.not. found) return
            f = simplified(eng, coefficient*(-func*v**(1 - n)/(n - 1) + a/(n - 1)*rest))
            return
        end if
        if (name == "exp") then
            f = exp(b)*exponential_integral(simplified(eng, a*v))
        else
            ! sin(a v + b) = -sin(|a| v - b) and cos(a v + b) = cos(|a| v - b) for a < 0.
            if (a_value < 0.0_dp) then
                a = simplified(eng, -a)
                b = simplified(eng, -b)
                if (name == "sin") coefficient = -coefficient
            end if
            au = simplified(eng, a*v)
            if (name == "sin") then
                f = cos(b)*sine_integral(au) + sin(b)*cosine_integral(au)
            else
                f = cos(b)*cosine_integral(au) - sin(b)*sine_integral(au)
            end if
        end if
        f = simplified(eng, coefficient*f)
        found = .true.
    end function special_quotient

    !> c*s with c distributed over the terms of a sum s, so that like terms of
    !> the enclosing result can merge.
    function distribute(eng, c, s) result(r)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t),          intent(in)    :: c, s
        type(expr_t)                         :: r
        integer :: k
        if (s%kind() /= NK_ADD) then
            r = simplified(eng, c*s)
            return
        end if
        r = simplified(eng, c*s%arg(1))
        do k = 2, s%nargs()
            r = r + simplified(eng, c*s%arg(k))
        end do
        r = simplified(eng, r)
    end function distribute

    !> log(u)**n with a natural n, or an inverse trigonometric or hyperbolic
    !> function of u, for u depending on v.
    logical function parts_factor(e, v) result(yes)
        type(expr_t), intent(in) :: e, v
        type(expr_t) :: base, exponent
        yes = .false.
        if (.not. has_var(e, v)) return
        if (e%kind() == NK_POW) then
            base = e%arg(1)
            exponent = e%arg(2)
            if (exponent%kind() /= NK_INT) return
            if (exponent%int_value() < 1) return
            if (base%kind() /= NK_FUNC .or. base%nargs() /= 1) return
            yes = chars(base%name()) == "log"
            return
        end if
        if (e%kind() /= NK_FUNC .or. e%nargs() /= 1) return
        select case (chars(e%name()))
        case ("log", "atan", "asin", "acos", "asinh", "acosh", "atanh")
            yes = .true.
        end select
    end function parts_factor

    logical function is_exp(e) result(yes)
        type(expr_t), intent(in) :: e
        yes = .false.
        if (e%kind() /= NK_FUNC .or. e%nargs() /= 1) return
        yes = chars(e%name()) == "exp"
    end function is_exp

    !> v, v**k with a natural k, a sum of such terms, or a constant.
    recursive logical function polynomial_factor(e, v) result(yes)
        type(expr_t), intent(in) :: e, v
        type(expr_t) :: exponent
        integer :: k
        yes = .true.
        if (.not. has_var(e, v) .or. e == v) return
        yes = .false.
        select case (e%kind())
        case (NK_POW)
            exponent = e%arg(2)
            if (exponent%kind() /= NK_INT) return
            if (exponent%int_value() < 0) return
            yes = polynomial_factor(e%arg(1), v)
        case (NK_ADD, NK_MUL)
            do k = 1, e%nargs()
                if (.not. polynomial_factor(e%arg(k), v)) return
            end do
            yes = .true.
        end select
    end function polynomial_factor

    recursive logical function has_trig_or_exp(e, v) result(yes)
        type(expr_t), intent(in) :: e, v
        integer :: k
        yes = .false.
        if (.not. has_var(e, v)) return
        if (e%kind() == NK_FUNC) then
            yes = .true.
            return
        end if
        do k = 1, e%nargs()
            if (has_trig_or_exp(e%arg(k), v)) then
                yes = .true.
                return
            end if
        end do
    end function has_trig_or_exp

    !> Split a product into a variable-free coefficient, the summed
    !> arguments of its exponential factors and the remaining factors.
    recursive subroutine split_exponential(factor, v, coefficient, &
            polynomial, exponent, n_exponential)
        type(expr_t), intent(in) :: factor, v
        type(expr_t), intent(inout) :: coefficient, polynomial, exponent
        integer, intent(inout) :: n_exponential
        integer :: k

        if (factor%kind() == NK_MUL) then
            do k = 1, factor%nargs()
                call split_exponential(factor%arg(k), v, coefficient, &
                    polynomial, exponent, n_exponential)
            end do
            return
        end if
        if (.not. has_var(factor, v)) then
            coefficient = coefficient*factor
            return
        end if
        if (factor%kind() == NK_FUNC) then
            if (chars(factor%name()) == "exp" .and. factor%nargs() == 1) then
                exponent = exponent + factor%arg(1)
                n_exponential = n_exponential + 1
                return
            end if
        end if
        polynomial = polynomial*factor
    end subroutine split_exponential

    recursive subroutine collect_product_factor( &
            factor, v, coefficient, exponent, active, n_active, all_exponential)
        type(expr_t), intent(in) :: factor, v
        type(expr_t), intent(inout) :: coefficient, exponent, active
        integer, intent(inout) :: n_active
        logical, intent(inout) :: all_exponential
        integer :: k

        if (factor%kind() == NK_MUL) then
            do k = 1, factor%nargs()
                call collect_product_factor( &
                    factor%arg(k), v, coefficient, exponent, active, &
                    n_active, all_exponential)
            end do
            return
        end if

        if (.not. has_var(factor, v)) then
            coefficient = coefficient*factor
            return
        end if

        n_active = n_active + 1
        if (factor%kind() == NK_FUNC) then
            if (chars(factor%name()) == "exp" .or. &
                chars(factor%name()) == "Exp") then
                if (factor%nargs() == 1) then
                    if (n_active == 1) then
                        exponent = factor%arg(1)
                        active = factor
                    else
                        if (factor%arg(1) == -exponent) then
                            exponent = num(factor%a, 0)
                        else
                            exponent = exponent + factor%arg(1)
                        end if
                    end if
                    return
                end if
            end if
        end if
        all_exponential = .false.
        active = factor
    end subroutine collect_product_factor

    function combine_exponential_product(eng, e, v) result(r)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: e, v
        type(expr_t) :: r
        type(expr_t) :: coefficient, active, exponent
        integer :: k, n_active
        logical :: all_exponential

        r = e
        if (e%kind() /= NK_MUL) return
        coefficient = num(e%a, 1)
        active = num(e%a, 1)
        exponent = num(e%a, 0)
        n_active = 0
        all_exponential = .true.
        do k = 1, e%nargs()
            call collect_product_factor(e%arg(k), v, coefficient, exponent, &
                active, n_active, all_exponential)
        end do
        if (n_active <= 1 .or. .not. all_exponential) return
        r = coefficient*exp(simplified(eng, exponent))
    end function combine_exponential_product

    !> Powers. Four separate rules meet here, and the exponent decides which.
    recursive function integrate_power(eng, e, v, found, why, real_domain) result(f)
        type(native_engine_t),     intent(inout) :: eng
        type(expr_t),              intent(in)    :: e, v
        logical,                   intent(out)   :: found
        character(:), allocatable, intent(out)   :: why
        logical,                   intent(in)    :: real_domain
        type(expr_t)                             :: f
        type(expr_t) :: base, expo, slope, offset, angle
        real(dp) :: expo_value, base_value
        logical  :: linear, numeric_expo, numeric_base
        logical  :: minus_one, minus_half, quadratic_base

        found = .false.
        why = ""
        f = num(e%a, 0)

        base = e%arg(1)
        expo = e%arg(2)

        ! sqrt(u)**k is u**(k/2). Rewriting it is what lets 1/sqrt(1 - v**2)
        ! reach the quadratic rule: written with a division it arrives here as
        ! a sqrt raised to -1, whose base is a function application and matches
        ! nothing. The rewrite is an identity on the domain where sqrt(u) is
        ! real, which is the only domain the integral has anyway.
        if (is_numeric_power_of_sqrt(base, expo)) then
            f = antiderivative(eng, simplified(eng, &
                base%arg(1)**(expo*rat(e%a, 1_int64, 2_int64))), v, found, why, &
                real_domain)
            return
        end if

        ! sin(u)**2 and cos(u)**2 are elementary after the double-angle
        ! identity. Keep the same linear-argument and nonzero-slope proof as
        ! the ordinary function rules; otherwise a formal division by a zero
        ! slope would look verified while describing a different function.
        if (exponent_equals(expo, 2_int64, 1_int64)) then
            if (base%kind() == NK_FUNC) then
                if (base%nargs() == 1) then
                    if (chars(base%name()) == "sin" .or. &
                        chars(base%name()) == "cos") then
                        angle = base%arg(1)
                        call linear_in(eng, angle, v, slope, offset, linear)
                        if (linear) then
                            if (chars(base%name()) == "sin") then
                                f = v*rat(e%a, 1_int64, 2_int64) - &
                                    sin(num(e%a, 2)*angle)/ &
                                    (num(e%a, 4)*slope)
                            else
                                f = v*rat(e%a, 1_int64, 2_int64) + &
                                    sin(num(e%a, 2)*angle)/ &
                                    (num(e%a, 4)*slope)
                            end if
                            found = .true.
                            return
                        end if
                    end if
                end if
            end if
        end if

        ! b**(s*v + c): an exponential in disguise. Requires a numeric base
        ! that is positive and not one, so that log(base) is real and nonzero.
        if (.not. has_var(base, v)) then
            call linear_in(eng, expo, v, slope, offset, linear)
            if (.not. linear) then
                why = "constant base with a non-linear exponent"
                return
            end if
            call number_of(base, base_value, numeric_base)
            if (.not. numeric_base) then
                why = "exponential with a symbolic base: log(base) may be "// &
                    "zero or undefined"
                return
            end if
            if (base_value <= 0.0_dp .or. base_value == 1.0_dp) then
                why = "exponential base is not positive and different from one"
                return
            end if
            f = e/(slope*log(base))
            found = .true.
            return
        end if

        call number_of(expo, expo_value, numeric_expo)

        ! The branch between the logarithm and the power rule is decided on the
        ! exact exponent node, never on its double approximation: an exponent
        ! such as -100000000000000001/100000000000000000 rounds to -1.0 in
        ! real64 while its antiderivative is a power, not a logarithm.
        minus_one = exponent_equals(expo, -1_int64, 1_int64)
        minus_half = exponent_equals(expo, -1_int64, 2_int64)

        ! 1/q and 1/sqrt(q) for a quadratic q. Tried before the linear-base
        ! rule fails, because a quadratic base is not linear.
        quadratic_base = .false.
        if (minus_one .or. minus_half) then
            f = integrate_quadratic(eng, base, minus_one, v, found, &
                quadratic_base, why)
            if (found) return
        end if

        if (numeric_expo .and. expo%kind() == NK_INT) then
            if (expo%int_value() < 0) then
                f = linear_over_quadratic(eng, e, v, found, real_domain)
                if (found) return
            end if
        end if
        if (numeric_expo .and. expo%kind() == NK_RAT) then
            f = root_of_quadratic(eng, base, expo, v, found, real_domain)
            if (found) return
        end if
        if (expo%kind() == NK_INT) then
            f = reciprocal_trig(eng, base, expo, v, found, real_domain)
            if (found) return
        end if
        ! 1/log(s*v + b) = d/dv li(s*v + b)/s
        if (exponent_equals(expo, -1_int64, 1_int64) .and. base%kind() == NK_FUNC) then
            if (chars(base%name()) == "log" .and. base%nargs() == 1) then
                call linear_in(eng, base%arg(1), v, slope, offset, linear)
                if (linear) then
                    f = logarithmic_integral(base%arg(1))/slope
                    found = .true.
                    return
                end if
            end if
        end if

        call linear_in(eng, base, v, slope, offset, linear)
        if (.not. linear) then
            ! Keep the quadratic rule's reason when it applies: it names the
            ! branch that is missing, which the generic message does not.
            if (.not. quadratic_base) then
                why = "power of a base that is neither linear nor a "// &
                    "quadratic this module recognises"
            end if
            return
        end if

        if (.not. numeric_expo) then
            why = "symbolic exponent: the antiderivative of u**n has one "// &
                "shape for n = -1 and another otherwise"
            return
        end if

        if (minus_one) then
            if (real_domain) then
                ! log|base| is numerically stable across the whole dynamic
                ! range: squaring first underflows for tiny bases and
                ! overflows for large ones even though log|base| itself is
                ! finite. The real-domain verifier checks either side of the
                ! zero of a linear base.
                f = log(abs(base))/slope
            else
                ! The SymPy-compatible complex/default domain uses the
                ! principal logarithm, not the real antiderivative log|u|.
                f = log(base)/slope
            end if
        else
            f = base**(expo + 1)/(slope*(expo + 1))
        end if
        found = .true.
    end function integrate_power

    !> q**(-1) and q**(-1/2) for a quadratic q = c2*v**2 + c1*v + c0 with
    !> numeric coefficients.
    !>
    !> Both formulas are written out with a symbolic square root of the
    !> discriminant, so no root has to come out rational. The sign conditions
    !> select the branch that is elementary in the reals: an arctangent needs a
    !> denominator with no real root, an arcsine needs the radicand to be a
    !> downward parabola with two real roots. Everything else -- a positive
    !> discriminant under 1/q, which is a partial-fraction logarithm, and the
    !> degenerate double root -- is refused, because doing the logarithmic case
    !> properly is the rational-function algorithm this module does not have.
    function integrate_quadratic(eng, q, reciprocal, v, found, recognised, &
            why) result(f)
        type(native_engine_t),     intent(inout) :: eng
        type(expr_t),              intent(in)    :: q, v
        logical,                   intent(in)    :: reciprocal
        logical,                   intent(out)   :: found
        logical,                   intent(out)   :: recognised
        character(:), allocatable, intent(out)   :: why
        type(expr_t)                             :: f
        type(expr_t) :: c2, c1, c0, root, u
        real(dp) :: v2, v1, v0, disc
        logical  :: quadratic, n2, n1, n0

        found = .false.
        recognised = .false.
        why = ""
        f = num(q%a, 0)

        call quadratic_in(eng, q, v, c2, c1, c0, quadratic)
        if (.not. quadratic) then
            why = "base is not a quadratic in the variable"
            return
        end if

        call number_of(c2, v2, n2)
        call number_of(c1, v1, n1)
        call number_of(c0, v0, n0)
        if (.not. (n2 .and. n1)) then
            why = "quadratic with symbolic coefficients: the sign of the "// &
                "discriminant decides the branch and is unknown"
            return
        end if
        if (.not. n0) then
            why = "quadratic with symbolic coefficients: the sign of the "// &
                "discriminant decides the branch and is unknown"
            return
        end if
        if (v2 == 0.0_dp) then
            why = "base is linear, not quadratic"
            return
        end if

        recognised = .true.
        disc = v1*v1 - 4.0_dp*v2*v0

        if (reciprocal) then
            ! Integral dv/q = 2/sqrt(-D) * atan((2*c2*v + c1)/sqrt(-D)),
            ! valid when D < 0, where the denominator has no real zero.
            if (disc >= 0.0_dp) then
                why = "1/quadratic with a non-negative discriminant is a "// &
                    "partial-fraction logarithm, which needs the rational "// &
                    "algorithm this module does not implement"
                return
            end if
            root = simplified(eng, sqrt(-(c1*c1 - 4*c2*c0)))
            u = distribute(eng, 1/root, 2*c2*v + c1)
            f = 2*atan(u)/root
            found = .true.
            return
        end if

        ! Integral dv/sqrt(q) with c2 < 0 and D > 0:
        !   -asin((2*c2*v + c1)/sqrt(D))/sqrt(-c2).
        if (v2 >= 0.0_dp .or. disc <= 0.0_dp) then
            why = "1/sqrt(quadratic) outside the arcsine case (needs a "// &
                "negative leading coefficient and a positive discriminant)"
            return
        end if
        root = sqrt(c1*c1 - 4*c2*c0)
        u = (2*c2*v + c1)/root
        f = -asin(u)/sqrt(-c2)
        found = .true.
    end function integrate_quadratic

    !> c (alpha*v + beta)/q**n for a quadratic q = c2*v**2 + c1*v + c0 with
    !> numeric coefficients and discriminant D = c1**2 - 4 c2 c0. With
    !> q' = 2 c2 v + c1 the numerator is A q' + B, A = alpha/(2 c2),
    !> B = beta - A c1, and
    !>   integral(q'/q) = log|q|,  integral(q'/q**n) = -1/((n-1) q**(n-1)),
    !>   integral(1/q) = 2/sqrt(-D) atan(q'/sqrt(-D))                (D < 0),
    !>                 = log|(q' - sqrt(D))/(q' + sqrt(D))|/sqrt(D)  (D > 0),
    !>   integral(1/q**n) = q'/((n-1)(-D) q**(n-1))
    !>                      + 2 c2 (2n-3)/((n-1)(-D)) integral(1/q**(n-1)).
    function linear_over_quadratic(eng, e, v, found, real_domain) result(f)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t),          intent(in)    :: e, v
        logical,               intent(out)   :: found
        logical,               intent(in)    :: real_domain
        type(expr_t)                         :: f
        type(expr_t), allocatable :: factors(:)
        type(expr_t) :: coefficient, numerator, q, factor, exponent
        type(expr_t) :: c2, c1, c0, alpha, beta, slope, a, b, qp, d, root, total
        real(dp) :: v2, v1, v0, disc
        logical :: quadratic, linear, n2, n1, n0, have_q, have_numerator
        integer :: k, n, j

        found = .false.
        f = num(e%a, 0)
        if (e%kind() == NK_MUL) then
            allocate (factors(e%nargs()))
            do k = 1, e%nargs()
                factors(k) = e%arg(k)
            end do
        else
            factors = [e]
        end if
        coefficient = num(e%a, 1)
        numerator = num(e%a, 1)
        have_q = .false.
        have_numerator = .false.
        n = 0
        do k = 1, size(factors)
            factor = factors(k)
            if (.not. has_var(factor, v)) then
                coefficient = coefficient*factor
            else if (factor%kind() == NK_POW .and. .not. have_q) then
                exponent = factor%arg(2)
                if (exponent%kind() /= NK_INT) return
                if (exponent%int_value() >= 0 .or. exponent%int_value() < -32) return
                n = int(-exponent%int_value())
                q = factor%arg(1)
                have_q = .true.
            else if (.not. have_numerator) then
                numerator = factor
                have_numerator = .true.
            else
                return
            end if
        end do
        if (.not. have_q) return
        call quadratic_in(eng, q, v, c2, c1, c0, quadratic)
        if (.not. quadratic) return
        call number_of(c2, v2, n2)
        call number_of(c1, v1, n1)
        call number_of(c0, v0, n0)
        if (.not. (n2 .and. n1 .and. n0) .or. v2 == 0.0_dp) return
        if (have_numerator) then
            call linear_in(eng, numerator, v, slope, beta, linear)
            if (.not. linear) return
            alpha = slope
        else
            alpha = num(e%a, 0)
            beta = num(e%a, 1)
        end if
        if (has_other_symbol(alpha, v) .or. has_other_symbol(beta, v)) return
        ! The sign is read from the exact discriminant; a double root is left
        ! to partial fractions.
        d = simplified(eng, c1*c1 - 4*c2*c0)
        if (d == num(e%a, 0)) return
        call number_of(d, disc, n0)
        if (.not. n0) return
        qp = 2*c2*v + c1
        a = simplified(eng, alpha/(2*c2))
        b = simplified(eng, beta - a*c1)
        ! integral(1/q)
        if (disc < 0.0_dp) then
            root = simplified(eng, sqrt(-d))
            total = 2*atan(distribute(eng, 1/root, qp))/root
        else
            root = sqrt(d)
            if (real_domain) then
                total = log(abs((qp - root)/(qp + root)))/root
            else
                total = log((qp - root)/(qp + root))/root
            end if
        end if
        do j = 2, n
            total = qp/((j - 1)*(-d)*q**(j - 1)) + 2*c2*(2*j - 3)/((j - 1)*(-d))*total
        end do
        f = distribute(eng, coefficient*b, simplified(eng, total))
        if (.not. (a == num(e%a, 0))) then
            if (n > 1) then
                total = -1/((n - 1)*q**(n - 1))
            else if ((disc < 0.0_dp .and. v2 > 0.0_dp) .or. .not. real_domain) then
                total = log(q)
            else
                total = log(abs(q))
            end if
            f = simplified(eng, f + simplified(eng, coefficient*a*total))
        end if
        found = .true.
    end function linear_over_quadratic

    !> Standard antiderivatives, with the argument allowed to be linear in the
    !> variable. The linear substitution u = s*v + b contributes the 1/s; any
    !> other argument is refused, since a general substitution would need to
    !> find the inner function's derivative among the other factors, and there
    !> are no other factors by the time this is reached.
    function integrate_function(eng, e, v, found, why, real_domain) result(f)
        type(native_engine_t),     intent(inout) :: eng
        type(expr_t),              intent(in)    :: e, v
        logical,                   intent(out)   :: found
        character(:), allocatable, intent(out)   :: why
        logical,                   intent(in)    :: real_domain
        type(expr_t)                             :: f
        type(expr_t) :: u, slope, offset, primitive
        character(:), allocatable :: name
        logical :: linear

        found = .false.
        why = ""
        f = num(e%a, 0)

        name = chars(e%name())

        if (e%nargs() /= 1) then
            why = "no rule for "//name//" with "//itoa(e%nargs())//" arguments"
            return
        end if

        u = e%arg(1)
        if (name == "exp") then
            f = gaussian(eng, u, v, found)
            if (found) return
        else if (name == "sqrt") then
            f = root_of_quadratic(eng, u, rat(e%a, 1_int64, 2_int64), v, found, &
                real_domain)
            if (found) return
        end if
        call linear_in(eng, u, v, slope, offset, linear)
        if (.not. linear) then
            why = name//" of an argument that is not linear in the "// &
                "variable, with a provably nonzero slope"
            return
        end if

        select case (name)
        case ("sin");  primitive = -cos(u)
        case ("cos");  primitive = sin(u)
            ! -log|cos u|, written with the square so that it stays real where
            ! cos u < 0 and tan u is perfectly regular.
        case ("tan");  primitive = -log(cos(u)*cos(u))*rat(e%a, 1_int64, 2_int64)
        case ("exp");  primitive = exp(u)
        case ("sinh"); primitive = cosh(u)
        case ("cosh"); primitive = sinh(u)
        case ("log");  primitive = u*log(u) - u
        case ("sqrt"); primitive = 2*u*sqrt(u)*rat(e%a, 1_int64, 3_int64)
        case default
            why = "no antiderivative rule for "//name
            return
        end select

        f = primitive/slope
        found = .true.
    end function integrate_function

    ! ---------------------------------------------------------- verifier --

    !> Differentiate the candidate and demand the integrand back.
    !>
    !> The symbolic test comes first because it is a proof: if the difference
    !> simplifies to zero, the identity holds everywhere the expressions are
    !> defined. The native simplifier is not complete, though, so an unknown
    !> verdict is not evidence of a wrong answer -- it is no evidence at all,
    !> and the numeric sampling below is what turns it into evidence. Sampling
    !> at several unrelated points cannot prove an identity, but a wrong
    !> antiderivative disagrees at almost every point, so surviving six of them
    !> is a strong check and, crucially, an independent one: the sampler
    !> evaluates numbers and knows nothing about the rules that built the
    !> candidate.
    subroutine verify(eng, candidate, integrand, v, good, why)
        type(native_engine_t),     intent(inout) :: eng
        type(expr_t),              intent(in)    :: candidate, integrand, v
        logical,                   intent(out)   :: good
        character(:), allocatable, intent(out)   :: why
        type(engine_result_t) :: verdict
        type(expr_t) :: derivative, residual

        good = .false.
        why = ""

        derivative = simplified(eng, diff(candidate, v))
        residual = simplified(eng, derivative - integrand)

        verdict = eng%zero_test(residual)
        if (verdict%ok) then
            if (verdict%verdict == VERDICT_TRUE) then
                good = .true.
                return
            end if
            ! A VERDICT_FALSE is a proof that the residual is a nonzero
            ! number, so the candidate is wrong. Sampling cannot overrule a
            ! proof, and a residual smaller than the sample tolerance would
            ! otherwise let it.
            if (verdict%verdict == VERDICT_FALSE) then
                why = "the derivative of the candidate does not reproduce "// &
                    "the integrand (the symbolic zero test proved the "// &
                    "residual is nonzero)"
                return
            end if
        end if

        call sample_check(derivative, integrand, v, good, why)
        if (.not. good) then
            why = "the derivative of the candidate does not reproduce the "// &
                "integrand ("//why//")"
        end if
    end subroutine verify

    !> Compare the two expressions numerically at several points. Any symbol
    !> other than the integration variable is bound to a fixed unremarkable
    !> value, so the comparison is of two functions of one variable.
    subroutine sample_check(derivative, integrand, v, good, why)
        type(expr_t),              intent(in)  :: derivative, integrand, v
        logical,                   intent(out) :: good
        character(:), allocatable, intent(out) :: why
        type(binding_t) :: b
        type(str_t), allocatable :: names(:)
        type(expr_t) :: combined
        real(dp) :: left, right, scale
        integer  :: k, slot, usable
        logical  :: left_ok, right_ok

        good = .false.
        why = ""

        ! Take the free symbols of both sides at once, so a symbol that occurs
        ! only in the candidate still gets a value.
        combined = derivative + integrand
        call collect_free_symbols(combined, names)

        allocate (b%names(size(names)))
        allocate (b%values(size(names)))
        b%n = size(names)
        slot = 0
        do k = 1, size(names)
            b%names(k) = names(k)
            if (chars(names(k)) == chars(v%name())) then
                b%values(k) = 0.0_dp
            else
                slot = slot + 1
                b%values(k) = spectator_value(slot)
            end if
        end do

        usable = 0
        do k = 1, N_SAMPLES
            if (k == 7 .and. usable >= MIN_USABLE_SAMPLES) exit
            call set_variable(b, chars(v%name()), SAMPLES(k))
            left = eval_expr(derivative, b, left_ok)
            right = eval_expr(integrand, b, right_ok)
            if (.not. left_ok .or. .not. right_ok) cycle
            if (left /= left .or. right /= right) cycle
            usable = usable + 1
            scale = max(1.0_dp, abs(right))
            if (abs(left - right) > SAMPLE_TOLERANCE*scale) then
                why = "they differ at v = "//real_text(SAMPLES(k))
                return
            end if
        end do

        if (usable < MIN_USABLE_SAMPLES) then
            why = "the symbolic zero test was inconclusive and too few "// &
                "sample points are defined to decide numerically"
            return
        end if

        good = .true.
    end subroutine sample_check

    !> Values for symbols other than the integration variable. They are away
    !> from 0 and 1 and from each other, so a candidate that is wrong by a
    !> factor of such a symbol shows up rather than cancelling.
    pure function spectator_value(slot) result(x)
        integer, intent(in) :: slot
        real(dp)            :: x
        x = 1.3_dp + 0.37_dp*real(modulo(slot, 7), dp)
    end function spectator_value

    subroutine set_variable(b, name, value)
        type(binding_t), intent(inout) :: b
        character(*),    intent(in)    :: name
        real(dp),        intent(in)    :: value
        integer :: k

        do k = 1, b%n
            if (chars(b%names(k)) == name) b%values(k) = value
        end do
    end subroutine set_variable

    ! ----------------------------------------------------------- helpers --

    function simplified(eng, e) result(s)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t),          intent(in)    :: e
        type(expr_t)                         :: s
        type(engine_result_t) :: r

        s = e
        r = eng%simplify(e)
        if (r%ok) s = r%value
    end function simplified

    !> Does the variable occur anywhere in the expression? Structural, not
    !> semantic: an occurrence that cancels still counts, which only ever makes
    !> a rule decline to fire.
    recursive function has_var(e, v) result(yes)
        type(expr_t), intent(in) :: e, v
        logical                  :: yes
        integer :: k

        yes = .false.
        if (.not. is_valid(e)) return
        if (e == v) then
            yes = .true.
            return
        end if
        do k = 1, e%nargs()
            if (has_var(e%arg(k), v)) then
                yes = .true.
                return
            end if
        end do
    end function has_var

    !> Write `e` as slope*v + offset, with both parts free of v and the slope
    !> provably nonzero.
    !>
    !> The decomposition is read off the derivative rather than pattern
    !> matched, so it sees through whatever shape the simplifier chose. The
    !> offset check is what makes this a proof of linearity: if e were
    !> quadratic, e - e'*v would still contain v and the test fails.
    !>
    !> The slope must be refuted by the zero test, not merely unknown to it.
    !> An unknown slope is the one case where the symbolic verification is
    !> worthless -- f(s*v)/s differentiates back to f(s*v) whatever s is,
    !> including zero, where the original integral is a constant instead.
    subroutine linear_in(eng, e, v, slope, offset, linear)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t),          intent(in)    :: e, v
        type(expr_t),          intent(out)   :: slope, offset
        logical,               intent(out)   :: linear
        type(engine_result_t) :: verdict
        real(dp) :: slope_value
        logical :: numeric_slope

        linear = .false.
        slope = num(e%a, 0)
        offset = num(e%a, 0)

        slope = simplified(eng, diff(e, v))
        if (has_var(slope, v)) return

        offset = simplified(eng, e - slope*v)
        if (has_var(offset, v)) return

        verdict = eng%zero_test(slope)
        if (.not. verdict%ok) return
        if (verdict%verdict /= VERDICT_FALSE) return
        call number_of(slope, slope_value, numeric_slope)
        if (.not. numeric_slope .or. slope_value == 0.0_dp) return

        linear = .true.
    end subroutine linear_in

    !> Write `e` as c2*v**2 + c1*v + c0 with all coefficients free of v.
    subroutine quadratic_in(eng, e, v, c2, c1, c0, quadratic)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t),          intent(in)    :: e, v
        type(expr_t),          intent(out)   :: c2, c1, c0
        logical,               intent(out)   :: quadratic
        type(expr_t) :: first

        quadratic = .false.
        c2 = num(e%a, 0)
        c1 = num(e%a, 0)
        c0 = num(e%a, 0)

        first = simplified(eng, diff(e, v))
        c2 = simplified(eng, diff(first, v)*rat(e%a, 1_int64, 2_int64))
        if (has_var(c2, v)) return

        c1 = simplified(eng, first - 2*c2*v)
        if (has_var(c1, v)) return

        c0 = simplified(eng, e - c2*v*v - c1*v)
        if (has_var(c0, v)) return

        quadratic = .true.
    end subroutine quadratic_in

    !> The numeric value of a closed expression. An expression with a free
    !> symbol has no value, and reporting one -- by treating the symbol as zero
    !> -- would let a sign test below run on a number nobody supplied.
    subroutine number_of(e, value, ok)
        type(expr_t), intent(in)  :: e
        real(dp),     intent(out) :: value
        logical,      intent(out) :: ok
        type(binding_t) :: empty
        type(str_t), allocatable :: names(:)

        value = 0.0_dp
        ok = .false.

        call collect_free_symbols(e, names)
        if (size(names) > 0) return

        allocate (empty%names(0))
        allocate (empty%values(0))
        empty%n = 0

        value = eval_expr(e, empty, ok)
        if (.not. ok) return
        if (value /= value) then
            ok = .false.
            value = 0.0_dp
            return
        end if
        if (abs(value) > huge(1.0_dp)) then
            ok = .false.
            value = 0.0_dp
        end if
    end subroutine number_of

    !> Is this a sqrt application raised to a numeric power? Written as nested
    !> tests rather than a chain of .and., because neither operator short
    !> circuits and name() is only meaningful once the kind is known.
    function is_numeric_power_of_sqrt(base, expo) result(yes)
        type(expr_t), intent(in) :: base, expo
        logical                  :: yes
        real(dp) :: value
        logical  :: numeric

        yes = .false.
        if (base%kind() /= NK_FUNC) return
        if (base%nargs() /= 1) return
        if (chars(base%name()) /= "sqrt") return
        call number_of(expo, value, numeric)
        yes = numeric
    end function is_numeric_power_of_sqrt

    !> Is `e` exactly the rational p/q? Decided on the exact node, never on a
    !> double: an exponent one part in 10**17 away from -1 rounds to -1.0 in
    !> real64 and would otherwise be integrated as a logarithm.
    function exponent_equals(e, p, q) result(yes)
        type(expr_t),   intent(in) :: e
        integer(int64), intent(in) :: p, q
        logical                    :: yes
        integer(int64) :: n, d

        yes = .false.
        select case (e%kind())
        case (NK_INT)
            n = e%int_value()
            d = 1_int64
        case (NK_RAT)
            n = e%int_value()
            d = e%den_value()
        case (NK_REAL)
            ! -1 and -1/2 are exact in binary, so an exact comparison is the
            ! right test here and no rounding slack is granted.
            yes = e%real_value() == real(p, dp)/real(q, dp)
            return
        case default
            return
        end select
        if (d == 0_int64) return
        ! Keep the cross multiplication inside int64. A magnitude this large
        ! cannot be the normalised form of -1 or -1/2 anyway, so refusing to
        ! decide it is the same answer as deciding it.
        if (abs(n) > huge(1_int64)/4_int64) return
        if (abs(d) > huge(1_int64)/4_int64) return
        yes = n*q == p*d
    end function exponent_equals

    function itoa(n) result(text)
        integer, intent(in) :: n
        character(:), allocatable :: text
        character(len=16) :: buf

        write (buf, '(i0)') n
        text = trim(buf)
    end function itoa

    function real_text(x) result(text)
        real(dp), intent(in) :: x
        character(:), allocatable :: text
        character(len=32) :: buf

        write (buf, '(f0.7)') x
        text = trim(adjustl(buf))
    end function real_text

end module fortsym_integrate
