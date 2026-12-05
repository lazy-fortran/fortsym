module fortsym_diff
    ! Symbolic differentiation, natively.
    !
    ! Differentiation is mechanical -- a fixed rule per node kind -- so it needs
    ! no computer algebra system. Doing it here rather than through an engine
    ! matters at scale: a three-dimensional chart produces nine metric
    ! components and twenty-seven of their derivatives, and paying a conversion
    ! (or worse, a subprocess) for each would dominate everything else.
    !
    ! Results are not generally simplified. Exact zeros and literal exact
    ! exponent shifts preserve polynomial domains under repeated differentiation.
    ! Composed constant exponents require normalization before differentiation;
    ! broader simplification belongs to the engines and the council.
    use, intrinsic :: iso_fortran_env, only: int64
    use fortsym_string, only: str_t, str, chars
    use fortsym_arena, only: arena_t, NK_INT, NK_RAT, NK_REAL, NK_SYM, &
        NK_CONST, NK_ADD, NK_MUL, NK_POW, NK_FUNC, NK_BIG_INT, NK_BIG_RAT, &
        NK_ALGEBRAIC
    use fortsym_exact, only: exact_sub, exact_add, exact_mul, exact_pow
    use fortsym_expr, only: expr_t, sym, num, exact, func, partial, is_valid, &
        besselj, besseli, besselk, legendrep, legendreq, elliptic_k, elliptic_e, polylog, &
        operator(+), operator(-), operator(*), operator(/), operator(**), &
        operator(==), sin, cos, tan, exp, log, sqrt, abs, sinh, cosh, tanh
    use fortsym_elliptic_log, only: elliptic_k_log_a, elliptic_k_log_b
    implicit none
    private

    public :: diff, diff_n, partial_derivative, reduced_exponent, tidy_numbers

contains

    !> Derivative of `e` with respect to the symbol `v`, with its exact
    !> numbers multiplied out.
    function diff(e, v) result(d)
        type(expr_t), intent(in) :: e, v
        type(expr_t)             :: d

        d = tidy_numbers(diff_node(e, v))
    end function diff

    recursive function diff_node(e, v) result(d)
        type(expr_t), intent(in) :: e, v
        type(expr_t)             :: d
        type(arena_t), pointer :: a
        type(expr_t) :: term
        integer :: k, n

        a => e%a

        select case (e%kind())

        case (NK_INT, NK_RAT, NK_BIG_INT, NK_BIG_RAT, NK_REAL, NK_CONST, &
                NK_ALGEBRAIC)
            d = num(a, 0)

        case (NK_SYM)
            ! Every other symbol is treated as independent of v. Chain rules
            ! between symbols belong to the caller, which knows the dependency
            ! structure; guessing one here would be wrong more often than right.
            if (e == v) then
                d = num(a, 1)
            else
                d = num(a, 0)
            end if

        case (NK_ADD)
            d = num(a, 0)
            do k = 1, e%nargs()
                term = diff_node(e%arg(k), v)
                if (is_zero(term)) cycle
                if (is_zero(d)) then
                    d = term
                else
                    d = d + term
                end if
            end do

        case (NK_MUL)
            d = diff_product(e, v)

        case (NK_POW)
            d = diff_power(e, v)

        case (NK_FUNC)
            d = diff_function(e, v)

        case default
            d = num(a, 0)
        end select
    end function diff_node

    !> Product rule over an n-ary product: sum over each factor of its
    !> derivative times the others.
    recursive function diff_product(e, v) result(d)
        type(expr_t), intent(in) :: e, v
        type(expr_t)             :: d
        type(expr_t) :: term
        integer :: i, j, n

        n = e%nargs()
        d = num(e%a, 0)

        do i = 1, n
            term = diff_node(e%arg(i), v)
            if (is_zero(term)) cycle
            do j = 1, n
                if (j == i) cycle
                if (is_zero(e%arg(j))) then
                    term = num(e%a, 0)
                    exit
                end if
                term = term*e%arg(j)
            end do
            if (is_zero(term)) cycle
            if (is_zero(d)) then
                d = term
            else
                d = d + term
            end if
        end do
    end function diff_product

    !> Power rule.
    !>
    !> The general form is a**b * (b' * log(a) + b * a'/a), which is correct but
    !> introduces a logarithm. When the exponent does not depend on v -- by far
    !> the common case, and the only one that appears in a metric -- the
    !> elementary form b * a**(b-1) * a' avoids that, and avoids a log(a) that
    !> would be undefined for negative a even where the derivative is fine.
    recursive function diff_power(e, v) result(d)
        type(expr_t), intent(in) :: e, v
        type(expr_t)             :: d
        type(expr_t) :: base, expo, dbase, dexpo

        base = e%arg(1)
        expo = e%arg(2)
        if (is_zero(expo)) then
            d = num(e%a, 0)
            return
        end if
        dbase = diff_node(base, v)
        if (is_one(expo)) then
            d = dbase
            return
        end if
        dexpo = diff_node(expo, v)

        if (is_zero(dexpo)) then
            if (is_zero(dbase)) then
                d = num(e%a, 0)
                return
            end if
            d = expo*base**reduced_exponent(expo)*dbase
            return
        end if

        if (is_zero(dbase)) then
            d = base**expo*log(base)*dexpo
            return
        end if

        d = base**expo*(dexpo*log(base) + expo*dbase/base)
    end function diff_power

    !> Chain rule for a named function.
    recursive function diff_function(e, v) result(d)
        type(expr_t), intent(in) :: e, v
        type(expr_t)             :: d
        type(expr_t) :: x, dx, y, dy, denom, term
        type(expr_t) :: one_arg(1), two_args(2), three_args(3)
        type(expr_t), allocatable :: list_args(:)
        type(arena_t), pointer :: a
        character(:), allocatable :: name
        integer :: k, order, first_arg

        a => e%a
        name = chars(e%name())

        ! List is a container, not a mathematical function of its elements.
        ! Differentiating it componentwise preserves the Wolfram rule
        ! D[{f, g}, x] == {D[f, x], D[g, x]}; treating List as an opaque
        ! applied function instead manufactures Derivative[List, ...] nodes
        ! and prevents later Dot/Cross/Transpose evaluation.
        if (name == "List") then
            allocate (list_args(e%nargs()))
            do k = 1, e%nargs()
                list_args(k) = diff_node(e%arg(k), v)
            end do
            d = func("List", list_args)
            return
        end if

        if (e%nargs() == 0) then
            d = num(a, 0)
            return
        end if

        ! Piecewise differentiation is branchwise. Conditions are preserved,
        ! while the derivative at a branch boundary remains the caller's
        ! responsibility because the ordinary derivative need not exist there.
        if (name == "Piecewise") then
            d = diff_piecewise(e, v)
            return
        end if

        if (name == "If" .and. e%nargs() == 3) then
            three_args(1) = e%arg(1)
            three_args(2) = diff_node(e%arg(2), v)
            three_args(3) = diff_node(e%arg(3), v)
            d = func("If", three_args)
            return
        end if

        if (derivative_order(name, order)) then
            first_arg = order + 2
            d = num(a, 0)
            do k = first_arg, e%nargs()
                dx = diff_node(e%arg(k), v)
                if (is_zero(dx)) cycle
                term = partial_derivative(e, k - first_arg + 1)
                if (.not. is_one(dx)) term = term*dx
                if (is_zero(d)) then
                    d = term
                else
                    d = d + term
                end if
            end do
            return
        end if

        ! A displayed partial derivative is an operator node, so differentiating
        ! its operand preserves that operator instead of manufacturing an
        ! opaque applied-function name.
        if (name == "partial" .and. e%nargs() == 2) then
            d = partial(diff_node(e%arg(1), v), e%arg(2))
            return
        end if

        ! Differentiating the series Li_s(z) = sum z**k/k**s (DLMF 25.12.10)
        ! term by term gives d Li_s(z)/dz = Li_(s-1)(z)/z.
        ! The order keeps the generic partial derivative.
        if (name == "polylog" .and. e%nargs() == 2) then
            dx = diff_node(e%arg(1), v)
            d = num(a, 0)
            if (.not. is_zero(dx)) d = partial_derivative(e, 1)*dx
            x = e%arg(2)
            dx = diff_node(x, v)
            if (.not. is_zero(dx)) d = d + polylog(e%arg(1) - 1, x)/x*dx
            return
        end if

        ! DLMF 10.6.1 gives
        !   d J_n(x)/dx = (J_(n-1)(x) - J_(n+1)(x))/2.
        ! Keeping the order symbolic makes the rule valid beyond integer n and
        ! directly yields J_0' = -J_1 after the native simplifier is applied.
        ! https://dlmf.nist.gov/10.6.E1
        if (name == "besselj") then
            x = e%arg(2)
            dx = diff_node(x, v)
            if (is_zero(dx)) then
                d = num(a, 0)
                return
            end if
            d = (besselj(e%arg(1) - 1, x) - besselj(e%arg(1) + 1, x))*dx/2
            return
        end if

        ! DLMF 10.29.1 gives
        !   d I_n(x)/dx = (I_(n-1)(x) + I_(n+1)(x))/2.
        if (name == "besseli") then
            x = e%arg(2)
            dx = diff_node(x, v)
            if (is_zero(dx)) then
                d = num(a, 0)
                return
            end if
            d = (besseli(e%arg(1) - 1, x) + besseli(e%arg(1) + 1, x))*dx/2
            return
        end if

        ! DLMF 10.29.3 gives
        !   d K_n(x)/dx = -(K_(n-1)(x) + K_(n+1)(x))/2.
        if (name == "besselk") then
            x = e%arg(2)
            dx = diff_node(x, v)
            if (is_zero(dx)) then
                d = num(a, 0)
                return
            end if
            d = -(besselk(e%arg(1) - 1, x) + besselk(e%arg(1) + 1, x))*dx/2
            return
        end if

        ! Complete elliptic integrals in the parameter m = k**2. DLMF 19.4.1
        !   dK/dk = (E - k'**2 K)/(k k'**2),   dE/dk = (E - K)/k,
        ! with dk/dm = 1/(2k), gives
        !   dK/dm = (E - (1-m) K)/(2 m (1-m)),   dE/dm = (E - K)/(2 m).
        ! https://dlmf.nist.gov/19.4.E1
        if (name == "elliptic_k" .or. name == "elliptic_e") then
            x = e%arg(1)
            dx = diff_node(x, v)
            if (is_zero(dx)) then
                d = num(a, 0)
                return
            end if
            if (name == "elliptic_k") then
                d = (elliptic_e(x) - (1 - x)*elliptic_k(x))*dx/(2*x*(1 - x))
            else
                d = (elliptic_e(x) - elliptic_k(x))*dx/(2*x)
            end if
            return
        end if

        ! Log-split pieces of K: the head of order n+1 is the q-derivative of
        ! the head of order n (fortnum ellip_k_log_a, ellip_k_log_b).
        if (name == "elliptic_k_log_a" .or. name == "elliptic_k_log_b") then
            x = e%arg(2)
            dx = diff_node(x, v)
            if (is_zero(dx)) then
                d = num(a, 0)
                return
            end if
            if (name == "elliptic_k_log_a") then
                d = elliptic_k_log_a(e%arg(1) + 1, x)*dx
            else
                d = elliptic_k_log_b(e%arg(1) + 1, x)*dx
            end if
            return
        end if

        ! DLMF 14.10.5, continued from the Ferrers interval to x > 1:
        ! (x^2-1) dY_nu^mu/dx =
        !     nu*x*Y_nu^mu - (nu+mu)*Y_(nu-1)^mu.
        ! Both Hobson P and Q satisfy the same relation in its regular range.
        if (name == "legendrep" .or. name == "legendreq") then
            x = e%arg(3)
            dx = diff_node(x, v)
            if (is_zero(dx)) then
                d = num(a, 0)
                return
            end if
            if (name == "legendrep") then
                term = legendrep(e%arg(1) - 1, e%arg(2), x)
            else
                term = legendreq(e%arg(1) - 1, e%arg(2), x)
            end if
            d = (e%arg(1)*x*e - (e%arg(1) + e%arg(2))*term)*dx/ &
                (x*x - 1)
            return
        end if

        x = e%arg(1)
        dx = diff_node(x, v)

        if (e%nargs() == 1) then
            if (is_zero(dx)) then
                d = num(a, 0)
                return
            end if
        end if

        ! Two-argument atan2 first: it has two derivatives to combine, and its
        ! argument order is (y, x).
        if (name == "atan2") then
            y = e%arg(2)
            dy = diff_node(y, v)
            denom = x*x + y*y
            d = (dx*y - x*dy)/denom
            return
        end if

        select case (name)
        case ("sin");   d = cos(x)*dx
        case ("cos");   d = -sin(x)*dx
        case ("tan");   d = dx/cos(x)**2
        case ("asin");  d = dx/sqrt(1 - x**2)
        case ("acos");  d = -dx/sqrt(1 - x**2)
        case ("atan");  d = dx/(1 + x**2)
        case ("sinh");  d = cosh(x)*dx
        case ("cosh");  d = sinh(x)*dx
        case ("tanh");  d = dx/cosh(x)**2
        case ("csc");   d = -cos(x)/sin(x)**2*dx
        case ("sec");   d = sin(x)/cos(x)**2*dx
        case ("cot");   d = -dx/sin(x)**2
        case ("csch");  d = -cosh(x)/sinh(x)**2*dx
        case ("sech");  d = -sinh(x)/cosh(x)**2*dx
        case ("coth");  d = -dx/sinh(x)**2
        case ("asinh"); d = dx/sqrt(x**2 + 1)
        case ("acosh"); d = dx/sqrt(x**2 - 1)
        case ("atanh"); d = dx/(1 - x**2)
        case ("exp");   d = exp(x)*dx
        case ("log");   d = dx/x
        case ("abs");   d = x/abs(x)*dx
        case ("sqrt");  d = dx/(2*sqrt(x))
        case ("erf");   d = 2*exp(-x**2)*dx/sqrt(pi_of(a))
        case ("erfi");  d = 2*exp(x**2)*dx/sqrt(pi_of(a))
        case ("Si");    d = sin(x)/x*dx
        case ("Ci");    d = cos(x)/x*dx
        case ("Ei");    d = exp(x)/x*dx
        case ("li");    d = dx/log(x)
        case ("erfc");  d = -2*exp(-x**2)*dx/sqrt(pi_of(a))
        case ("LambertW")
            ! W' = W/(x*(1 + W))
            one_arg(1) = x
            d = func("LambertW", one_arg)/(x*(1 + func("LambertW", one_arg)))*dx
        case ("gamma")
            one_arg(1) = x
            two_args(1) = zero_of(a)
            two_args(2) = x
            d = func("gamma", one_arg)*func("polygamma", two_args)*dx
        case ("loggamma")
            two_args(1) = zero_of(a)
            two_args(2) = x
            d = func("polygamma", two_args)*dx
        case default
            ! The chain rule must visit every argument. Treating only arg(1)
            ! silently made d psi(r,u)/du zero. Partial derivatives are kept as
            ! opaque applications with a canonical, sorted multi-index.
            d = num(a, 0)
            do k = 1, e%nargs()
                dx = diff_node(e%arg(k), v)
                if (is_zero(dx)) cycle
                term = partial_derivative(e, k)
                if (.not. is_one(dx)) term = term*dx
                if (is_zero(d)) then
                    d = term
                else
                    d = d + term
                end if
            end do
        end select
    end function diff_function

    recursive function diff_piecewise(e, v) result(d)
        type(expr_t), intent(in) :: e, v
        type(expr_t) :: d
        type(expr_t), allocatable :: output(:)
        type(expr_t) :: pair_args(2), pair, branches, default_value, first
        type(expr_t) :: piecewise_args(2)
        integer :: k, nbranches

        if (e%nargs() < 1) then
            d = e
            return
        end if
        first = e%arg(1)
        if (first%kind() /= NK_FUNC) then
            d = e
            return
        end if
        if (chars(first%name()) /= "List") then
            d = e
            return
        end if
        branches = first
        nbranches = branches%nargs()
        allocate (output(nbranches))
        do k = 1, nbranches
            pair = branches%arg(k)
            if (pair%kind() /= NK_FUNC) then
                d = e
                return
            end if
            if (chars(pair%name()) /= "List") then
                d = e
                return
            end if
            if (pair%nargs() /= 2) then
                d = e
                return
            end if
            pair_args(1) = diff_node(pair%arg(1), v)
            pair_args(2) = pair%arg(2)
            output(k) = func("List", pair_args)
        end do
        ! The result keeps the {branch list, default} shape of the input, so
        ! it can be differentiated, simplified and lowered again.
        piecewise_args(1) = func("List", output)
        if (e%nargs() >= 2) then
            default_value = e%arg(2)
            piecewise_args(2) = diff_node(default_value, v)
        else
            piecewise_args(2) = num(e%a, 0)
        end if
        d = func("Piecewise", piecewise_args)
    end function diff_piecewise

    !> Symbolic partial derivative of an applied function.
    !>
    !> The internal application is
    !>   DerivativeN(head, i1, ..., iN, arg1, ..., argM)
    !> with sorted argument indices. Sorting makes mixed partials canonical,
    !> under the standard smooth-function convention used by symbolic CASes.
    function partial_derivative(e, arg_index) result(d)
        type(expr_t), intent(in) :: e
        integer,      intent(in) :: arg_index
        type(expr_t)             :: d
        type(expr_t), allocatable :: args(:)
        type(expr_t) :: index_expr
        integer, allocatable :: indices(:)
        integer :: old_order, new_order, n_original, k, first_arg
        character(:), allocatable :: name

        name = chars(e%name())
        if (derivative_order(name, old_order)) then
            first_arg = old_order + 2
            n_original = e%nargs() - old_order - 1
            new_order = old_order + 1
            allocate (indices(new_order))
            do k = 1, old_order
                index_expr = e%arg(k + 1)
                indices(k) = int(index_expr%int_value())
            end do
            indices(new_order) = arg_index
            call sort_integers(indices)

            allocate (args(1 + new_order + n_original))
            args(1) = e%arg(1)
            do k = 1, new_order
                args(k + 1) = num(e%a, indices(k))
            end do
            do k = 1, n_original
                args(1 + new_order + k) = e%arg(first_arg + k - 1)
            end do
        else
            old_order = 0
            new_order = 1
            n_original = e%nargs()
            allocate (args(2 + n_original))
            args(1) = sym(e%a, name)
            args(2) = num(e%a, arg_index)
            do k = 1, n_original
                args(k + 2) = e%arg(k)
            end do
        end if

        d = func("Derivative"//chars(str(new_order)), args)
    end function partial_derivative

    function derivative_order(name, order) result(yes)
        character(*), intent(in)  :: name
        integer,      intent(out) :: order
        logical                   :: yes
        integer :: ios

        yes = .false.
        order = 0
        if (len(name) <= 10) return
        if (name(1:10) /= "Derivative") return
        read (name(11:), *, iostat=ios) order
        if (ios /= 0) return
        if (order < 1) return
        yes = .true.
    end function derivative_order

    pure subroutine sort_integers(values)
        integer, intent(inout) :: values(:)
        integer :: i, j, key

        do i = 2, size(values)
            key = values(i)
            j = i - 1
            do while (j >= 1)
                if (values(j) <= key) exit
                values(j + 1) = values(j)
                j = j - 1
            end do
            values(j + 1) = key
        end do
    end subroutine sort_integers

    function pi_of(a) result(p)
        type(arena_t), target, intent(inout) :: a
        type(expr_t)                         :: p
        p = sym(a, "pi")
        p%id = a%const("pi")
    end function pi_of

    function zero_of(a) result(z)
        type(arena_t), target, intent(inout) :: a
        type(expr_t)                         :: z
        z = num(a, 0)
    end function zero_of

    pure function is_zero(e) result(yes)
        type(expr_t), intent(in) :: e
        logical                  :: yes
        yes = .false.
        if (.not. is_valid(e)) return
        if (e%a%kind_of(e%id) == NK_INT) yes = e%a%num_of(e%id) == 0_int64
    end function is_zero

    !> `e` with the exact numbers of every sum and product combined into one
    !> coefficient, unit coefficients dropped and numeric integer powers
    !> evaluated: 2*x*1*2 becomes 4*x and x**(3 - 1) becomes x**2. Every
    !> rewrite is exact for all inputs, infinities and nan included, so a
    !> zero coefficient stays a factor.
    function tidy_numbers(e) result(r)
        type(expr_t), intent(in) :: e
        type(expr_t) :: r
        integer, allocatable :: memo(:)

        r = e
        if (.not. is_valid(e)) return
        allocate (memo(e%a%size()), source=0)
        r%id = tidy_node(e%a, e%id, memo)
    end function tidy_numbers

    recursive function tidy_node(a, id, memo) result(out)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: id
        integer, intent(inout) :: memo(:)
        integer :: out, k, kind, child, coefficient
        integer, allocatable :: kept(:), args(:)
        type(str_t) :: value
        logical :: ok, numeric, changed

        if (id <= size(memo)) then
            if (memo(id) > 0) then
                out = memo(id)
                return
            end if
        end if
        out = id
        kind = a%kind_of(id)
        select case (kind)
        case (NK_ADD, NK_MUL)
            allocate (kept(0))
            numeric = .false.
            changed = .false.
            do k = 1, a%nargs_of(id)
                child = tidy_node(a, a%arg_of(id, k), memo)
                if (child /= a%arg_of(id, k)) changed = .true.
                if (.not. is_exact_kind(a%kind_of(child))) then
                    kept = [kept, child]
                    cycle
                end if
                if (.not. numeric) then
                    value = a%exact_text_of(child)
                    numeric = .true.
                    cycle
                end if
                changed = .true.
                if (kind == NK_ADD) then
                    value = exact_add(chars(value), chars(a%exact_text_of(child)), ok)
                else
                    value = exact_mul(chars(value), chars(a%exact_text_of(child)), ok)
                end if
                if (.not. ok) then
                    out = id
                    call remember()
                    return
                end if
            end do
            if (numeric) then
                coefficient = a%exact(chars(value), ok)
                if (.not. ok) then
                    out = id
                    call remember()
                    return
                end if
                if (kind == NK_MUL .and. chars(value) == "1") then
                    changed = .true.
                else if (kind == NK_ADD .and. chars(value) == "0") then
                    changed = .true.
                else
                    kept = [coefficient, kept]
                end if
            end if
            if (.not. changed) then
                out = id
            else if (size(kept) == 0) then
                out = a%int(merge(1_int64, 0_int64, kind == NK_MUL))
            else if (size(kept) == 1) then
                out = kept(1)
            else if (kind == NK_ADD) then
                out = a%add(kept)
            else
                out = a%mul(kept)
            end if
        case (NK_POW)
            child = tidy_node(a, a%arg_of(id, 1), memo)
            k = tidy_node(a, a%arg_of(id, 2), memo)
            out = id
            if (is_exact_kind(a%kind_of(child)) .and. a%kind_of(k) == NK_INT) then
                if (abs(a%num_of(k)) <= 64_int64 .and. &
                    chars(a%exact_text_of(child)) /= "0") then
                    value = exact_pow(chars(a%exact_text_of(child)), a%num_of(k), ok)
                    if (ok) then
                        out = a%exact(chars(value), ok)
                        if (.not. ok) out = id
                    end if
                end if
            end if
            if (out == id .and. (child /= a%arg_of(id, 1) .or. k /= a%arg_of(id, 2))) &
                out = a%pow(child, k)
        case (NK_FUNC)
            if (a%nargs_of(id) > 0) then
                allocate (args(a%nargs_of(id)))
                changed = .false.
                do k = 1, size(args)
                    args(k) = tidy_node(a, a%arg_of(id, k), memo)
                    if (args(k) /= a%arg_of(id, k)) changed = .true.
                end do
                if (changed) out = a%func(chars(a%name_of(id)), args)
            end if
        end select
        call remember()
    contains
        subroutine remember()
            if (id <= size(memo)) memo(id) = out
        end subroutine remember
    end function tidy_node

    pure logical function is_exact_kind(kind)
        integer, intent(in) :: kind
        is_exact_kind = kind == NK_INT .or. kind == NK_RAT .or. &
            kind == NK_BIG_INT .or. kind == NK_BIG_RAT
    end function is_exact_kind

    !> expo - 1, computed exactly when expo is a number, so the power rule
    !> gives x**2 rather than x**(3 - 1).
    function reduced_exponent(expo) result(reduced)
        type(expr_t), intent(in) :: expo
        type(expr_t) :: reduced
        type(str_t) :: text
        logical :: ok

        reduced = expo - 1
        select case (expo%kind())
        case (NK_INT, NK_RAT, NK_BIG_INT, NK_BIG_RAT)
            text = exact_sub(chars(expo%a%exact_text_of(expo%id)), "1", ok)
            if (ok) reduced = exact(expo%a, chars(text))
        end select
    end function reduced_exponent

    pure function is_one(e) result(yes)
        type(expr_t), intent(in) :: e
        logical                  :: yes
        yes = .false.
        if (.not. is_valid(e)) return
        if (e%a%kind_of(e%id) == NK_INT) yes = e%a%num_of(e%id) == 1_int64
    end function is_one

    !> Repeated differentiation with respect to the same symbol.
    function diff_n(e, v, order) result(d)
        type(expr_t), intent(in) :: e, v
        integer,      intent(in) :: order
        type(expr_t)             :: d
        integer :: k

        d = e
        do k = 1, order
            d = diff_node(d, v)
        end do
    end function diff_n

end module fortsym_diff
