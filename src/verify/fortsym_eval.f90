module fortsym_eval
    ! Numeric evaluation of an expression, natively.
    !
    ! Written in Fortran rather than delegated to an engine for three reasons:
    ! it makes the numeric probe independent of whichever engine produced the
    ! expression, which is what makes the probe a real second opinion; it has no
    ! per-call process or conversion cost, so a thousand probe points is cheap;
    ! and it is the first piece of the native engine tracked in issue #11.
    !
    ! Undefined results are reported, not signalled. A probe deliberately
    ! evaluates at arbitrary points, so hitting a pole or a branch cut is an
    ! ordinary event: the caller needs to know the point was unusable and try
    ! another, not to have the program stop.
    use, intrinsic :: iso_fortran_env, only: real64
    use fortsym_string, only: str_t, chars
    use fortsym_arena, only: arena_t, NK_INT, NK_RAT, NK_REAL, NK_SYM, &
        NK_CONST, NK_ADD, NK_MUL, NK_POW, NK_FUNC, NK_BIG_INT, NK_BIG_RAT, &
        NK_BIG_REAL, NK_ALGEBRAIC
    use fortsym_expr, only: expr_t
    use fortsym_exact, only: exact_to_real
    implicit none
    private

    public :: binding_t, eval_expr, collect_free_symbols

    integer, parameter :: dp = real64

    real(dp), parameter :: PI_VALUE = &
        3.141592653589793238462643383279502884_dp
    real(dp), parameter :: E_VALUE = &
        2.718281828459045235360287471352662498_dp

    !> Values for the free symbols of an expression.
    type :: binding_t
        type(str_t), allocatable :: names(:)
        real(dp),    allocatable :: values(:)
        integer                  :: n = 0
    end type binding_t

contains

    !> Collect free symbols into caller-owned storage. The subroutine form is
    !> used on hot and diagnostic paths so an allocatable function result is
    !> never passed through an assumed-shape argument as a hidden temporary.
    subroutine collect_free_symbols(e, names)
        type(expr_t), intent(in) :: e
        type(str_t), allocatable, intent(out) :: names(:)
        type(str_t), allocatable :: buffer(:)
        logical,     allocatable :: seen(:)
        integer :: n

        allocate (buffer(32))
        allocate (seen(e%a%size()), source=.false.)
        n = 0
        call gather(e%a, e%id, buffer, n, seen)
        allocate (names(n))
        if (n > 0) names(1:n) = buffer(1:n)
    end subroutine collect_free_symbols

    recursive subroutine gather(a, id, buffer, n, seen)
        type(arena_t),            intent(in)    :: a
        integer,                  intent(in)    :: id
        type(str_t), allocatable, intent(inout) :: buffer(:)
        integer,                  intent(inout) :: n
        logical,                  intent(inout) :: seen(:)
        type(str_t), allocatable :: bigger(:)
        integer :: k

        if (seen(id)) return
        seen(id) = .true.

        if (a%kind_of(id) == NK_SYM) then
            if (n >= size(buffer)) then
                allocate (bigger(size(buffer)*2))
                bigger(1:n) = buffer(1:n)
                call move_alloc(bigger, buffer)
            end if
            n = n + 1
            buffer(n) = a%name_of(id)
            return
        end if

        do k = 1, a%nargs_of(id)
            call gather(a, a%arg_of(id, k), buffer, n, seen)
        end do
    end subroutine gather

    !> Evaluate. `defined` is false when the result is not a usable real number:
    !> a pole, a negative logarithm, an unbound symbol, or a function this
    !> evaluator does not implement.
    function eval_expr(e, b, defined) result(v)
        type(expr_t),    intent(in)  :: e
        type(binding_t), intent(in)  :: b
        logical,         intent(out) :: defined
        real(dp)                     :: v
        defined = .true.
        v = ev(e%a, e%id, b, defined)
    end function eval_expr

    recursive function ev(a, id, b, defined) result(v)
        type(arena_t),   intent(in)    :: a
        integer,         intent(in)    :: id
        type(binding_t), intent(in)    :: b
        logical,         intent(inout) :: defined
        real(dp)                       :: v
        integer :: k
        real(dp) :: acc, base, expo
        character(:), allocatable :: text

        v = 0.0_dp
        if (.not. defined) return

        select case (a%kind_of(id))

        case (NK_INT)
            v = real(a%num_of(id), dp)

        case (NK_RAT)
            v = real(a%num_of(id), dp)/real(a%den_of(id), dp)

        case (NK_BIG_INT, NK_BIG_RAT)
            v = exact_to_real(chars(a%exact_text_of(id)), defined)

        case (NK_BIG_REAL)
            text = chars(a%real_text_of(id))
            read (text, *, iostat=k) v
            if (k /= 0) defined = .false.

        case (NK_ALGEBRAIC)
            ! A real64 probe must not project an exact complex or algebraic
            ! value without an explicit numerical policy.
            defined = .false.

        case (NK_REAL)
            v = a%real_of(id)

        case (NK_SYM)
            v = lookup(b, chars(a%name_of(id)), defined)

        case (NK_CONST)
            select case (chars(a%name_of(id)))
            case ("pi"); v = PI_VALUE
            case ("e");  v = E_VALUE
            case default
                ! The imaginary unit has no real value; a real probe cannot
                ! evaluate here and must say so rather than invent one.
                defined = .false.
            end select

        case (NK_ADD)
            acc = 0.0_dp
            do k = 1, a%nargs_of(id)
                acc = acc + ev(a, a%arg_of(id, k), b, defined)
                if (.not. defined) return
            end do
            v = acc

        case (NK_MUL)
            acc = 1.0_dp
            do k = 1, a%nargs_of(id)
                acc = acc*ev(a, a%arg_of(id, k), b, defined)
                if (.not. defined) return
            end do
            v = acc

        case (NK_POW)
            base = ev(a, a%arg_of(id, 1), b, defined)
            if (.not. defined) return
            expo = ev(a, a%arg_of(id, 2), b, defined)
            if (.not. defined) return
            v = power(base, expo, defined)

        case (NK_FUNC)
            v = apply(a, id, b, defined)

        case default
            defined = .false.
        end select

        if (defined) then
            ! Overflow and invalid operations produce values that would poison
            ! any comparison downstream, so they are reported as undefined here.
            if (v /= v) defined = .false.
            if (abs(v) > huge(1.0_dp)/2) defined = .false.
        end if
    end function ev

    function lookup(b, name, defined) result(v)
        type(binding_t), intent(in)    :: b
        character(*),    intent(in)    :: name
        logical,         intent(inout) :: defined
        real(dp)                       :: v
        integer :: k

        v = 0.0_dp
        do k = 1, b%n
            if (len(chars(b%names(k))) == len(name)) then
                if (chars(b%names(k)) == name) then
                    v = b%values(k)
                    return
                end if
            end if
        end do
        defined = .false.
    end function lookup

    !> Real powers, with the cases that have no real value reported rather than
    !> silently producing a NaN.
    function power(base, expo, defined) result(v)
        real(dp), intent(in)    :: base, expo
        logical,  intent(inout) :: defined
        real(dp)                :: v
        integer :: n

        v = 0.0_dp

        if (base == 0.0_dp .and. expo < 0.0_dp) then
            defined = .false. ! pole
            return
        end if

        if (expo == nint(expo) .and. abs(expo) < 1.0e6_dp) then
            ! An integer exponent is valid for a negative base, and the integer
            ! form is both faster and exact for small powers.
            n = nint(expo)
            v = base**n
            return
        end if

        if (base < 0.0_dp) then
            defined = .false. ! non-integer power of a negative number
            return
        end if

        v = base**expo
    end function power

    recursive function apply(a, id, b, defined) result(v)
        type(arena_t),   intent(in)    :: a
        integer,         intent(in)    :: id
        type(binding_t), intent(in)    :: b
        logical,         intent(inout) :: defined
        real(dp)                       :: v
        real(dp) :: x, y
        integer :: order
        character(:), allocatable :: name

        v = 0.0_dp
        name = chars(a%name_of(id))

        ! The head fixes the arity. Reading an argument that is not there would
        ! index past the node's argument list, so a call with the wrong number of
        ! arguments has no value instead.
        if (name == "besselj" .or. name == "besseli" .or. name == "besselk" &
            .or. name == "polylog" .or. name == "atan2" .or. name == "elliptic_k_log_a" .or. &
            name == "elliptic_k_log_b") then
            if (a%nargs_of(id) /= 2) then
                defined = .false.
                return
            end if
        else if (a%nargs_of(id) /= 1) then
            defined = .false.
            return
        end if

        if (name == "besselj" .or. name == "besseli" .or. name == "besselk") then
            x = ev(a, a%arg_of(id, 1), b, defined)
            if (.not. defined) return
            if (x /= real(nint(x), dp)) then
                defined = .false.
                return
            end if
            order = nint(x)
            y = ev(a, a%arg_of(id, 2), b, defined)
            if (.not. defined) return
            if (name == "besselj") then
                v = bessel_jn(order, y)
            else if (name == "besseli") then
                v = modified_bessel_i(order, y)
            else
                v = modified_bessel_k(order, y, defined)
            end if
            return
        end if

        if (name == "polylog") then
            x = ev(a, a%arg_of(id, 1), b, defined)
            if (.not. defined) return
            y = ev(a, a%arg_of(id, 2), b, defined)
            if (.not. defined) return
            v = polylog_real(x, y, defined)
            return
        end if

        if (name == "elliptic_k_log_a" .or. name == "elliptic_k_log_b") then
            x = ev(a, a%arg_of(id, 1), b, defined)
            if (.not. defined) return
            if (x /= real(nint(x), dp) .or. x < 0.0_dp) then
                defined = .false.
                return
            end if
            order = nint(x)
            y = ev(a, a%arg_of(id, 2), b, defined)
            if (.not. defined) return
            if (.not. (y >= 0.0_dp .and. y < 1.0_dp)) then
                defined = .false.
                return
            end if
            v = elliptic_log_piece(order, y, name == "elliptic_k_log_b")
            return
        end if

        x = ev(a, a%arg_of(id, 1), b, defined)
        if (.not. defined) return

        if (name == "atan2") then
            y = ev(a, a%arg_of(id, 2), b, defined)
            if (.not. defined) return
            if (x == 0.0_dp .and. y == 0.0_dp) then
                defined = .false.
                return
            end if
            v = atan2(x, y)
            return
        end if

        select case (name)
        case ("sin");  v = sin(x)
        case ("cos");  v = cos(x)
        case ("tan")
            if (abs(cos(x)) < 1.0e-12_dp) then
                defined = .false.
            else
                v = tan(x)
            end if
        case ("asin")
            if (abs(x) > 1.0_dp) then
                defined = .false.
            else
                v = asin(x)
            end if
        case ("acos")
            if (abs(x) > 1.0_dp) then
                defined = .false.
            else
                v = acos(x)
            end if
        case ("atan");  v = atan(x)
        case ("sinh");  v = sinh(x)
        case ("cosh");  v = cosh(x)
        case ("tanh");  v = tanh(x)
        case ("asinh"); v = asinh(x)
        case ("acosh")
            if (x < 1.0_dp) then
                defined = .false.
            else
                v = acosh(x)
            end if
        case ("atanh")
            if (abs(x) >= 1.0_dp) then
                defined = .false.
            else
                v = atanh(x)
            end if
        case ("exp");   v = exp(x)
        case ("log")
            if (x <= 0.0_dp) then
                defined = .false.
            else
                v = log(x)
            end if
        case ("sqrt")
            if (x < 0.0_dp) then
                defined = .false.
            else
                v = sqrt(x)
            end if
        case ("abs");   v = abs(x)
        case ("erf");   v = erf(x)
        case ("erfi");  v = erfi_real(x, defined)
        case ("Si", "Ci"); v = sine_cosine_integral(x, name == "Si", defined)
        case ("Ei");    v = exponential_integral_real(x, defined)
        case ("li")
            if (x < 0.0_dp .or. x == 1.0_dp) then
                defined = .false.
            else if (x > 0.0_dp) then
                v = exponential_integral_real(log(x), defined)
            end if
        case ("erfc");  v = erfc(x)
        case ("zeta")
            v = zeta_real(x, defined)
        case ("LambertW")
            if (x < -exp(-1.0_dp)) then
                defined = .false.
            else
                v = lambert_w0(x)
            end if
        case ("elliptic_k", "elliptic_e")
            ! Real-valued only below the logarithmic singularity at m = 1.
            if (x >= 1.0_dp) then
                defined = .false.
            else
                v = complete_elliptic(x, name == "elliptic_k")
            end if
        case ("gamma")
            if (x <= 0.0_dp) then
                defined = .false.
            else
                v = gamma(x)
            end if
        case ("loggamma")
            if (x <= 0.0_dp) then
                defined = .false.
            else
                v = log_gamma(x)
            end if
        case default
            ! An unknown head has no numeric value. Guessing one would make the
            ! probe agree with anything.
            defined = .false.
        end select
    end function apply

    !> erfi(x) = 2/sqrt(pi) sum_k x**(2k+1)/(k! (2k+1)), a series of positive
    !> terms, DLMF 7.6.1 with x -> i x. Beyond |x| = 26 the value overflows.
    function erfi_real(x, defined) result(v)
        real(dp), intent(in) :: x
        logical, intent(inout) :: defined
        real(dp) :: v, term, x2
        integer :: k
        v = 0.0_dp
        if (abs(x) > 26.0_dp) then
            defined = .false.
            return
        end if
        x2 = x*x
        term = x
        v = x
        do k = 1, 2000
            term = term*x2/real(k, dp)
            v = v + term/real(2*k + 1, dp)
            if (abs(term)/real(2*k + 1, dp) <= epsilon(1.0_dp)*abs(v)) exit
        end do
        v = 2.0_dp/sqrt(acos(-1.0_dp))*v
    end function erfi_real

    !> Si(x) for real x and Ci(x) for x > 0. For |x| <= 2 the power series
    !> DLMF 6.6.5 and 6.6.6, beyond it the continued fraction of
    !> E1(i x) = -Ci(x) + i (Si(x) - pi/2) (DLMF 6.5.4, 6.9.1) evaluated by
    !> the modified Lentz method.
    function sine_cosine_integral(x, sine, defined) result(v)
        real(dp), intent(in) :: x
        logical, intent(in) :: sine
        logical, intent(inout) :: defined
        real(dp) :: v
        real(dp), parameter :: euler_gamma = 0.57721566490153286061_dp
        real(dp), parameter :: tiny_value = 1.0e-300_dp
        real(dp) :: t, term, total, sign
        complex(dp) :: b, c, d, h, delta
        integer :: k
        v = 0.0_dp
        t = abs(x)
        if (.not. sine .and. x <= 0.0_dp) then
            defined = .false.
            return
        end if
        if (t == 0.0_dp) return
        if (t <= 2.0_dp) then
            if (sine) then
                term = t
                total = t
                do k = 1, 60
                    term = -term*t*t/real((2*k)*(2*k + 1), dp)
                    total = total + term/real(2*k + 1, dp)
                    if (abs(term) <= epsilon(1.0_dp)*abs(total)) exit
                end do
            else
                term = 1.0_dp
                total = euler_gamma + log(t)
                do k = 1, 60
                    term = -term*t*t/real((2*k - 1)*(2*k), dp)
                    total = total + term/real(2*k, dp)
                    if (abs(term) <= epsilon(1.0_dp)*abs(total)) exit
                end do
            end if
        else
            b = cmplx(1.0_dp, t, dp)
            c = cmplx(1.0_dp/tiny_value, 0.0_dp, dp)
            d = 1.0_dp/b
            h = d
            do k = 2, 1000
                b = b + 2.0_dp
                d = 1.0_dp/(-real((k - 1)**2, dp)*d + b)
                c = b - real((k - 1)**2, dp)/c
                delta = c*d
                h = h*delta
                if (abs(delta - 1.0_dp) <= epsilon(1.0_dp)) exit
            end do
            h = h*cmplx(cos(t), -sin(t), dp)
            if (sine) then
                total = acos(-1.0_dp)/2.0_dp + aimag(h)
            else
                total = -real(h, dp)
            end if
        end if
        sign = 1.0_dp
        if (sine .and. x < 0.0_dp) sign = -1.0_dp
        v = sign*total
    end function sine_cosine_integral

    !> Ei(x) for real x /= 0. For 0 < x <= 40 the series
    !> gamma + log(x) + sum x**k/(k k!) (DLMF 6.6.2) of positive terms, beyond
    !> it the asymptotic series exp(x)/x sum k!/x**k (DLMF 6.12.2) up to its
    !> smallest term. For x < 0, Ei(x) = -E1(-x) with the series DLMF 6.6.2 for
    !> -x <= 1 and the continued fraction DLMF 6.9.1 beyond.
    function exponential_integral_real(x, defined) result(v)
        real(dp), intent(in) :: x
        logical, intent(inout) :: defined
        real(dp) :: v
        real(dp), parameter :: euler_gamma = 0.57721566490153286061_dp
        real(dp), parameter :: tiny_value = 1.0e-300_dp
        real(dp) :: t, term, previous, b, c, d, h, delta
        integer :: k
        v = 0.0_dp
        if (x == 0.0_dp .or. x > 709.0_dp) then
            defined = .false.
            return
        end if
        if (x > 0.0_dp .and. x <= 40.0_dp) then
            term = 1.0_dp
            v = 0.0_dp
            do k = 1, 500
                term = term*x/real(k, dp)
                v = v + term/real(k, dp)
                if (term/real(k, dp) <= epsilon(1.0_dp)*v) exit
            end do
            v = v + euler_gamma + log(x)
        else if (x > 0.0_dp) then
            term = 1.0_dp
            v = 1.0_dp
            previous = huge(1.0_dp)
            do k = 1, 100
                term = term*real(k, dp)/x
                if (term >= previous .or. term <= epsilon(1.0_dp)) exit
                v = v + term
                previous = term
            end do
            v = v*exp(x)/x
        else
            t = -x
            if (t <= 1.0_dp) then
                term = 1.0_dp
                v = 0.0_dp
                do k = 1, 100
                    term = -term*t/real(k, dp)
                    v = v + term/real(k, dp)
                    if (abs(term/real(k, dp)) <= epsilon(1.0_dp)*abs(v)) exit
                end do
                ! E1(t) = -gamma - log(t) - sum (-t)**k/(k k!) and Ei(x) = -E1(t)
                v = euler_gamma + log(t) + v
            else
                b = t + 1.0_dp
                c = 1.0_dp/tiny_value
                d = 1.0_dp/b
                h = d
                do k = 1, 1000
                    b = b + 2.0_dp
                    d = 1.0_dp/(-real(k*k, dp)*d + b)
                    c = b - real(k*k, dp)/c
                    delta = c*d
                    h = h*delta
                    if (abs(delta - 1.0_dp) <= epsilon(1.0_dp)) exit
                end do
                v = -h*exp(-t)
            end if
        end if
    end function exponential_integral_real

    !> Riemann zeta(s) for real s /= 1. For s >= 0 from the alternating
    !> eta(s) = (1 - 2**(1-s)) zeta(s) by Borwein's algorithm 2 with n = 30,
    !> error below 3/(3 + sqrt(8))**30 ~ 1e-23 relative to eta (P. Borwein,
    !> CMS Conf. Proc. 27 (2000) 29). For s < 0 by the reflection
    !> zeta(s) = 2**s pi**(s-1) sin(pi s/2) gamma(1-s) zeta(1-s), DLMF 25.4.1.
    recursive function zeta_real(s, defined) result(z)
        real(dp), intent(in) :: s
        logical, intent(inout) :: defined
        real(dp) :: z
        integer, parameter :: n = 30
        real(dp), parameter :: pi_dp = acos(-1.0_dp)
        real(dp) :: d(0:n), term, eta, g
        integer :: i, k
        z = 0.0_dp
        if (s == 1.0_dp) then
            defined = .false.
            return
        end if
        if (s < 0.0_dp) then
            if (s == aint(s) .and. mod(s, 2.0_dp) == 0.0_dp) return
            if (1.0_dp - s > 171.0_dp) then
                defined = .false.
                return
            end if
            g = gamma(1.0_dp - s)
            z = 2.0_dp**s*pi_dp**(s - 1.0_dp)*sin(pi_dp*s/2.0_dp)*g*zeta_real(1.0_dp - s, defined)
            return
        end if
        ! d_k = n sum_{i<=k} (n+i-1)! 4**i/((n-i)! (2i)!), built from the term ratio.
        term = 1.0_dp/real(n, dp)
        d(0) = real(n, dp)*term
        do i = 1, n
            term = term*4.0_dp*real(n + i - 1, dp)*real(n - i + 1, dp)/ &
                (real(2*i - 1, dp)*real(2*i, dp))
            d(i) = d(i - 1) + real(n, dp)*term
        end do
        eta = 0.0_dp
        do k = n - 1, 0, -1
            eta = eta + (-1.0_dp)**k*(d(k) - d(n))/real(k + 1, dp)**s
        end do
        eta = -eta/d(n)
        z = -eta/expm1_dp((1.0_dp - s)*log(2.0_dp))
    end function zeta_real

    !> exp(x) - 1 without cancellation for small x: the rounding of
    !> u = exp(x) cancels in (u - 1) x/log(u) (Kahan).
    pure function expm1_dp(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y, u
        u = exp(x)
        if (u == 1.0_dp) then
            y = x
        else if (abs(x) < 1.0_dp) then
            y = (u - 1.0_dp)*x/log(u)
        else
            y = u - 1.0_dp
        end if
    end function expm1_dp

    !> Polylogarithm Li_s(z) for real s and real -1 <= z <= 1 (z = 1 needs
    !> s > 1). |z| <= 1/2 sums the series DLMF 25.12.10. For 1/2 < z < 1,
    !> with mu = log(z), DLMF 25.12.12 for s not a positive integer,
    !>   Li_s(e**mu) = gamma(1-s) (-mu)**(s-1) + sum_k zeta(s-k) mu**k/k!,
    !> and for s = m a positive integer the limit of the same expansion,
    !>   Li_m(e**mu) = mu**(m-1)/(m-1)! (H_(m-1) - log(-mu))
    !>                 + sum_(k /= m-1) zeta(m-k) mu**k/k!,
    !> both convergent for |mu| < 2 pi. -1 < z < -1/2 uses the duplication
    !> Li_s(z) = 2**(1-s) Li_s(z**2) - Li_s(-z), and Li_s(-1) = -eta(s).
    recursive function polylog_real(s, z, defined) result(v)
        real(dp), intent(in) :: s, z
        logical, intent(inout) :: defined
        real(dp) :: v
        real(dp) :: mu, power, term, previous, harmonic, zk
        integer :: k, m
        logical :: integer_order
        v = 0.0_dp
        if (z == 0.0_dp) return
        if (z > 1.0_dp .or. z < -1.0_dp .or. (z == 1.0_dp .and. s <= 1.0_dp)) then
            defined = .false.
            return
        end if
        if (z == 1.0_dp) then
            v = zeta_real(s, defined)
        else if (z == -1.0_dp) then
            if (s == 1.0_dp) then
                v = -log(2.0_dp)
            else
                v = expm1_dp((1.0_dp - s)*log(2.0_dp))*zeta_real(s, defined)
            end if
        else if (z < -0.5_dp) then
            v = 2.0_dp**(1.0_dp - s)*polylog_real(s, z*z, defined) - &
                polylog_real(s, -z, defined)
        else if (z <= 0.5_dp) then
            zk = 1.0_dp
            do k = 1, 5000
                zk = zk*z
                term = zk/real(k, dp)**s
                v = v + term
                if (abs(term) <= epsilon(1.0_dp)*abs(v) .and. k > -s) exit
            end do
        else
            mu = log(z)
            integer_order = s == aint(s) .and. s >= 1.0_dp
            m = nint(s)
            if (integer_order) then
                harmonic = 0.0_dp
                do k = 1, m - 1
                    harmonic = harmonic + 1.0_dp/real(k, dp)
                end do
            else
                v = gamma(1.0_dp - s)*(-mu)**(s - 1.0_dp)
            end if
            power = 1.0_dp
            previous = huge(1.0_dp)
            do k = 0, 200
                if (k > 0) power = power*mu/real(k, dp)
                if (integer_order .and. k == m - 1) then
                    term = power*(harmonic - log(-mu))
                else
                    term = zeta_real(s - real(k, dp), defined)*power
                end if
                if (.not. defined) return
                v = v + term
                ! zeta vanishes at the negative even integers, so one zero term
                ! does not end the series.
                if (k > max(m, 0) + 2 .and. abs(term) + abs(previous) <= &
                    epsilon(1.0_dp)*abs(v)) exit
                previous = term
            end do
        end if
    end function polylog_real

    !> The principal branch of W(x)*exp(W(x)) = x for x >= -1/e by Halley's
    !> iteration, started from the branch-point series near -1/e, from
    !> log(1 + x) for moderate x and from log(x) - log(log(x)) for large x.
    pure function lambert_w0(x) result(w)
        real(dp), intent(in) :: x
        real(dp) :: w, e, f, step
        integer :: k
        if (x == 0.0_dp) then
            w = 0.0_dp
            return
        end if
        if (x < -0.25_dp) then
            w = -1.0_dp + sqrt(2.0_dp*(1.0_dp + exp(1.0_dp)*x))
        else if (x < 3.0_dp) then
            w = log(1.0_dp + x)
        else
            w = log(x) - log(log(x))
        end if
        do k = 1, 50
            e = exp(w)
            f = w*e - x
            step = f/(e*(w + 1.0_dp) - (w + 2.0_dp)*f/(2.0_dp*w + 2.0_dp))
            w = w - step
            if (abs(step) <= 4.0_dp*epsilon(1.0_dp)*(1.0_dp + abs(w))) exit
        end do
    end function lambert_w0

    !> Real integer-order modified Bessel I_n, evaluated without relying on a
    !> compiler-specific intrinsic. The series is stable for the moderate
    !> arguments used by the evaluator and preserves I_{-n}=I_n.
    !> Complete elliptic integral K(m) (first) or E(m) (second kind) for
    !> m < 1 by the arithmetic-geometric mean, DLMF 19.8.1 and 19.8.6:
    !> K = pi/(2 M(1, sqrt(1-m))), E = K (1 - sum_n 2**(n-1) c_n**2),
    !> c_0**2 = m, c_(n+1) = (a_n - g_n)/2.
    pure function complete_elliptic(m, first_kind) result(value)
        real(dp), intent(in) :: m
        logical, intent(in) :: first_kind
        real(dp) :: value
        real(dp), parameter :: pi_dp = acos(-1.0_dp)
        real(dp) :: a, g, c, a_next, power, total
        integer :: n

        a = 1.0_dp
        g = sqrt(1.0_dp - m)
        power = 0.5_dp
        total = power*m
        do n = 1, 64
            c = 0.5_dp*(a - g)
            a_next = 0.5_dp*(a + g)
            g = sqrt(a*g)
            a = a_next
            power = 2.0_dp*power
            total = total + power*c*c
            if (abs(c) <= epsilon(1.0_dp)*a) exit
        end do
        value = pi_dp/(2.0_dp*a)
        if (.not. first_kind) value = value*(1.0_dp - total)
    end function complete_elliptic

    !> n-th derivative of A_K or B_K in K(1-q) = -ln(q) A_K/2 + B_K for q in
    !> [0,1): the DLMF 19.12.1 series term by term below q = 1/2, above it
    !> the derivatives of L y = q(1-q) y'' + (1-2q) y' - y/4 with L A_K = 0
    !> and L B_K = (1-q) A_K' - A_K/2.
    pure function elliptic_log_piece(order, q, b_part) result(value)
        integer, intent(in) :: order
        real(dp), intent(in) :: q
        logical, intent(in) :: b_part
        real(dp) :: value
        real(dp), parameter :: pi_dp = acos(-1.0_dp)
        real(dp) :: c, d, term, falling, kq, eq, km, em, m
        real(dp) :: pa(0:order + 1), pb(0:order + 1)
        integer :: n, j

        if (q < 0.5_dp) then
            c = 1.0_dp
            d = 2.0_dp*log(2.0_dp)
            value = 0.0_dp
            do n = 0, 400
                if (n > 0) then
                    c = c*((real(n, dp) - 0.5_dp)/real(n, dp))**2
                    d = d - 1.0_dp/(real(n, dp)*real(2*n - 1, dp))
                end if
                if (n < order) cycle
                falling = 1.0_dp
                do j = 0, order - 1
                    falling = falling*real(n - j, dp)
                end do
                term = c*falling
                if (n > order) term = term*q**(n - order)
                if (b_part) term = term*d
                value = value + term
                if (n > order + 2 .and. abs(term) < 1.0e-18_dp*abs(value)) exit
            end do
            return
        end if
        kq = complete_elliptic(q, .true.)
        eq = complete_elliptic(q, .false.)
        pa(0) = 2.0_dp/pi_dp*kq
        pa(1) = 2.0_dp/pi_dp*(eq - (1.0_dp - q)*kq)/(2.0_dp*q*(1.0_dp - q))
        do j = 0, order - 1
            pa(j + 2) = (-(j + 1)*(1.0_dp - 2.0_dp*q)*pa(j + 1) &
                + (j + 0.5_dp)**2*pa(j))/(q*(1.0_dp - q))
        end do
        if (.not. b_part) then
            value = pa(order)
            return
        end if
        m = 1.0_dp - q
        km = complete_elliptic(m, .true.)
        em = complete_elliptic(m, .false.)
        pb(0) = km + 0.5_dp*log(q)*pa(0)
        pb(1) = -(em - q*km)/(2.0_dp*m*q) + pa(0)/(2.0_dp*q) &
            + 0.5_dp*log(q)*pa(1)
        do j = 0, order - 2
            pb(j + 2) = ((1.0_dp - q)*pa(j + 1) - (j + 0.5_dp)*pa(j) &
                - (j + 1)*(1.0_dp - 2.0_dp*q)*pb(j + 1) &
                + (j + 0.5_dp)**2*pb(j))/(q*(1.0_dp - q))
        end do
        value = pb(order)
    end function elliptic_log_piece

    pure function modified_bessel_i(order, x) result(value)
        integer, intent(in) :: order
        real(dp), intent(in) :: x
        real(dp) :: value, term, positive_x
        integer :: n, k

        n = abs(order)
        positive_x = abs(x)
        term = (positive_x/2.0_dp)**n
        do k = 1, n
            term = term/real(k, dp)
        end do
        value = term
        do k = 0, 200
            term = term*(positive_x*positive_x/4.0_dp)/ &
                (real(k + 1, dp)*real(k + n + 1, dp))
            value = value + term
            if (abs(term) < 1.0e-16_dp*max(1.0_dp, abs(value))) exit
        end do
        if (x < 0.0_dp .and. modulo(n, 2) == 1) value = -value
    end function modified_bessel_i

    function modified_bessel_k(order, x, defined) result(value)
        ! K_n(x) = integral_0^infinity exp(-x cosh(t)) cosh(n t) dt.
        ! This conservative quadrature is for real positive probes only; the
        ! symbolic expression remains available outside that evaluator domain.
        integer, intent(in) :: order
        real(dp), intent(in) :: x
        logical, intent(inout) :: defined
        real(dp) :: value, h, t, weight, term, k0, k1, next
        integer, parameter :: nsteps = 4096
        integer :: k, n, recurrence_order

        value = 0.0_dp
        if (x <= 0.0_dp) then
            defined = .false.
            return
        end if
        n = abs(order)
        if (x <= 2.0_dp) then
            call modified_bessel_k01_series(x, k0, k1)
            if (n == 0) then
                value = k0
                return
            end if
            do recurrence_order = 1, n - 1
                next = k0 + 2.0_dp*real(recurrence_order, dp)*k1/x
                k0 = k1
                k1 = next
            end do
            value = k1
            return
        end if
        h = 12.0_dp/real(nsteps, dp)
        do k = 0, nsteps
            t = real(k, dp)*h
            term = exp(-x*cosh(t))*cosh(real(n, dp)*t)
            if (k == 0 .or. k == nsteps) then
                weight = 1.0_dp
            else if (mod(k, 2) == 0) then
                weight = 2.0_dp
            else
                weight = 4.0_dp
            end if
            value = value + weight*term
        end do
        value = value*h/3.0_dp
    end function modified_bessel_k

    !> Convergent DLMF 10.31.1--2 series for K_0 and K_1.  The previous
    !> fixed-range integral silently truncated K_n(x) when x was very small:
    !> its significant t range grows like log(1/x), far beyond t=12.
    pure subroutine modified_bessel_k01_series(x, k0, k1)
        real(dp), intent(in) :: x
        real(dp), intent(out) :: k0, k1
        real(dp), parameter :: euler_gamma = &
            0.577215664901532860606512090082402431_dp
        real(dp) :: q, term, harmonic, i0, i1, s0, ds0, scale
        integer :: k

        q = x*x/4.0_dp
        term = 1.0_dp
        harmonic = 0.0_dp
        i0 = 1.0_dp
        i1 = 0.0_dp
        s0 = 0.0_dp
        ds0 = 0.0_dp
        do k = 1, 200
            term = term*q/real(k*k, dp)
            harmonic = harmonic + 1.0_dp/real(k, dp)
            i0 = i0 + term
            i1 = i1 + 2.0_dp*real(k, dp)*term/x
            s0 = s0 + harmonic*term
            ds0 = ds0 + 2.0_dp*real(k, dp)*harmonic*term/x
            scale = max(1.0_dp, abs(i0), abs(s0))
            if (abs(term) < epsilon(1.0_dp)*scale) exit
        end do
        scale = log(x/2.0_dp) + euler_gamma
        k0 = -scale*i0 + s0
        k1 = i0/x + scale*i1 - ds0
    end subroutine modified_bessel_k01_series

end module fortsym_eval
