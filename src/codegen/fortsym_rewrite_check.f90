!> Numerical check that the rewrites of a kernel kept its value.
!>
!> The emitter rewrites every output before printing it: numbers folded,
!> powers merged, factors distributed, constants rounded to binary64. A wrong
!> rewrite would compile and run and only show as a wrong result downstream.
!> This module evaluates the output before and after the rewrites at a few
!> points, in real128 and once per node of the DAG, together with a first-order
!> bound on the rounding that the binary64 literals and the evaluation itself
!> contribute. A difference beyond that bound is a rewrite that changed the
!> value. Unknown functions, complex constants and points outside the domain of
!> the original are skipped, so the check never refuses a correct kernel for
!> lack of a value.
module fortsym_rewrite_check
    use, intrinsic :: iso_fortran_env, only: real128, int64
    use fortsym_arena, only: arena_t, NK_INT, NK_RAT, NK_REAL, NK_SYM, NK_CONST, &
        NK_ADD, NK_MUL, NK_POW, NK_FUNC, NK_BIG_INT, NK_BIG_RAT
    use fortsym_expr, only: expr_t
    use fortsym_string, only: chars
    implicit none
    private

    public :: check_rewrite

    integer, parameter :: qp = real128
    integer, parameter :: N_POINTS = 3
    !> Relative rounding of a binary64 literal and of one real128 operation.
    real(qp), parameter :: EPS64 = 2.0_qp**(-53), EPS128 = epsilon(1.0_qp)
    real(qp), parameter :: PI_QP = 3.14159265358979323846264338327950288_qp
    real(qp), parameter :: E_QP = 2.71828182845904523536028747135266250_qp

    !> Value, first-order rounding bound and whether the node has a value.
    type :: probe_t
        real(qp) :: v = 0.0_qp
        real(qp) :: err = 0.0_qp
        logical :: defined = .false.
        logical :: known = .false.
    end type probe_t

contains

    !> Whether `after` has the value of `before` at the probe points. `message`
    !> names the output and the point of the first difference.
    subroutine check_rewrite(before, after, output, ok, message)
        type(expr_t), intent(in) :: before, after
        character(*), intent(in) :: output
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(probe_t), allocatable :: memo_b(:), memo_a(:)
        type(probe_t) :: pb, pa
        integer :: point
        character(32) :: vb, va

        ok = .true.
        message = ""
        do point = 1, N_POINTS
            allocate (memo_b(before%a%size()), memo_a(after%a%size()))
            pb = probe(before%a, before%id, point, memo_b)
            pa = probe(after%a, after%id, point, memo_a)
            deallocate (memo_b, memo_a)
            ! At a pole or after cancellation the original has no determined
            ! value to compare with.
            if (.not. pb%defined) cycle
            if (pb%err >= 0.25_qp*abs(pb%v)) cycle
            if (.not. pa%defined) then
                ok = .false.
            else if (abs(pa%v - pb%v) > 8*(pa%err + pb%err) + tiny(1.0_qp)) then
                ok = .false.
            end if
            if (.not. ok) then
                write (vb, '(es24.16)') pb%v
                if (pa%defined) then
                    write (va, '(es24.16)') pa%v
                else
                    va = "no value"
                end if
                message = "kernel emitter: rewriting changed the value of output "// &
                    trim(output)//" at probe point "//achar(iachar('0') + point)// &
                    ": "//trim(adjustl(vb))//" before, "//trim(adjustl(va))//" after"
                return
            end if
        end do
    end subroutine check_rewrite

    !> The value of a symbol at a probe point, from its name alone so that
    !> both arenas agree: 0.6 to 1.6 in magnitude, distinct for distinct
    !> names in practice, positive at the first point and of either sign at
    !> the others.
    function symbol_value(name, point) result(v)
        character(*), intent(in) :: name
        integer, intent(in) :: point
        real(qp) :: v
        integer(int64) :: h
        integer :: k

        h = 1469598103_int64 + 7919_int64*point
        do k = 1, len(name)
            h = modulo(h*31_int64 + iachar(name(k:k)), 2147483647_int64)
        end do
        v = 0.6_qp + real(h, qp)/2147483647
        if (point > 1 .and. modulo(h, 2_int64) == 1) v = -v
    end function symbol_value

    !> Every number carries the rounding to binary64 that the fast form may
    !> apply to it: a*(2**64 + 1)/2**64 is emitted as a.
    recursive function probe(a, id, point, memo) result(p)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id, point
        type(probe_t), intent(inout) :: memo(:)
        type(probe_t) :: p, q
        integer :: k
        real(qp) :: rest

        if (id <= size(memo)) then
            if (memo(id)%known) then
                p = memo(id)
                return
            end if
        end if
        p%defined = .true.
        select case (a%kind_of(id))
        case (NK_INT)
            p%v = real(a%num_of(id), qp)
            p%err = EPS64*abs(p%v)
        case (NK_RAT)
            p%v = real(a%num_of(id), qp)/real(a%den_of(id), qp)
            p%err = EPS64*abs(p%v)
        case (NK_BIG_INT, NK_BIG_RAT)
            p%v = exact_value(chars(a%exact_text_of(id)), p%defined)
            p%err = EPS64*abs(p%v)
        case (NK_REAL)
            p%v = real(a%real_of(id), qp)
            p%err = EPS64*abs(p%v)
        case (NK_SYM)
            p%v = symbol_value(chars(a%name_of(id)), point)
        case (NK_CONST)
            select case (chars(a%name_of(id)))
            case ("pi")
                p%v = PI_QP
            case ("e", "E")
                p%v = E_QP
            case default
                p%defined = .false.
            end select
            p%err = EPS128*abs(p%v)
        case (NK_ADD)
            p%v = 0.0_qp
            do k = 1, a%nargs_of(id)
                q = probe(a, a%arg_of(id, k), point, memo)
                if (.not. q%defined) then
                    p%defined = .false.
                    exit
                end if
                p%v = p%v + q%v
                p%err = p%err + q%err + EPS128*abs(p%v)
            end do
        case (NK_MUL)
            p%v = 1.0_qp
            do k = 1, a%nargs_of(id)
                q = probe(a, a%arg_of(id, k), point, memo)
                if (.not. q%defined) then
                    p%defined = .false.
                    exit
                end if
                rest = p%v
                p%v = p%v*q%v
                p%err = abs(rest)*q%err + abs(q%v)*p%err + EPS128*abs(p%v)
            end do
        case (NK_POW)
            p = power_probe(a, id, point, memo)
        case (NK_FUNC)
            p = function_probe(a, id, point, memo)
        case default
            p%defined = .false.
        end select
        if (p%defined) then
            if (.not. (abs(p%v) <= huge(1.0_qp)/4)) p%defined = .false.
        end if
        p%known = .true.
        if (id <= size(memo)) memo(id) = p
    end function probe

    recursive function power_probe(a, id, point, memo) result(p)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id, point
        type(probe_t), intent(inout) :: memo(:)
        type(probe_t) :: p, base, expo
        integer :: n

        p%defined = .false.
        base = probe(a, a%arg_of(id, 1), point, memo)
        expo = probe(a, a%arg_of(id, 2), point, memo)
        if (.not. (base%defined .and. expo%defined)) return
        if (expo%v == aint(expo%v) .and. abs(expo%v) < 1.0e6_qp) then
            n = nint(expo%v)
            if (base%v == 0.0_qp .and. n < 0) return
            p%v = base%v**n
            if (base%v /= 0.0_qp) then
                p%err = abs(n*p%v/base%v)*base%err
            else
                p%err = 0.0_qp
            end if
        else
            if (base%v <= 0.0_qp) return
            p%v = base%v**expo%v
            p%err = abs(expo%v*p%v/base%v)*base%err + abs(p%v*log(base%v))*expo%err
        end if
        p%err = p%err + EPS128*abs(p%v)
        p%defined = .true.
    end function power_probe

    !> Functions of one argument with a real128 intrinsic; the rounding of the
    !> argument propagates through the derivative, taken by a central
    !> difference.
    recursive function function_probe(a, id, point, memo) result(p)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id, point
        type(probe_t), intent(inout) :: memo(:)
        type(probe_t) :: p, x
        real(qp) :: h, up, down
        character(:), allocatable :: name
        logical :: inside

        p%defined = .false.
        if (a%nargs_of(id) /= 1) return
        name = chars(a%name_of(id))
        x = probe(a, a%arg_of(id, 1), point, memo)
        if (.not. x%defined) return
        call apply(name, x%v, p%v, inside)
        if (.not. inside) return
        h = 1.0e-12_qp*max(1.0_qp, abs(x%v))
        call apply(name, x%v + h, up, inside)
        if (inside) call apply(name, x%v - h, down, inside)
        if (.not. inside) return
        p%err = abs(up - down)/(2*h)*x%err + EPS128*abs(p%v)
        p%defined = .true.
    end function function_probe

    !> f(x) for the functions the check knows; `inside` is false outside
    !> their real domain and for any other name.
    subroutine apply(name, x, v, inside)
        character(*), intent(in) :: name
        real(qp), intent(in) :: x
        real(qp), intent(out) :: v
        logical, intent(out) :: inside

        inside = .true.
        v = 0.0_qp
        select case (name)
        case ("sqrt")
            inside = x >= 0.0_qp
            if (inside) v = sqrt(x)
        case ("exp")
            inside = x < 11000.0_qp
            if (inside) v = exp(x)
        case ("log")
            inside = x > 0.0_qp
            if (inside) v = log(x)
        case ("sin")
            v = sin(x)
        case ("cos")
            v = cos(x)
        case ("tan")
            inside = abs(cos(x)) > 1.0e-20_qp
            if (inside) v = tan(x)
        case ("asin")
            inside = abs(x) < 1.0_qp
            if (inside) v = asin(x)
        case ("acos")
            inside = abs(x) < 1.0_qp
            if (inside) v = acos(x)
        case ("atan")
            v = atan(x)
        case ("sinh")
            v = sinh(x)
        case ("cosh")
            v = cosh(x)
        case ("tanh")
            v = tanh(x)
        case ("erf")
            v = erf(x)
        case ("erfc")
            v = erfc(x)
        case ("abs", "Abs")
            v = abs(x)
        case default
            inside = .false.
        end select
    end subroutine apply

    !> Value of an exact integer or rational given as decimal text p or p/q.
    function exact_value(text, defined) result(v)
        character(*), intent(in) :: text
        logical, intent(inout) :: defined
        real(qp) :: v, p, q
        integer :: slash, status

        v = 0.0_qp
        slash = index(text, "/")
        if (slash == 0) then
            read (text, *, iostat=status) p
            q = 1.0_qp
        else
            read (text(:slash - 1), *, iostat=status) p
            if (status == 0) read (text(slash + 1:), *, iostat=status) q
        end if
        if (status /= 0 .or. .not. (abs(p) <= huge(1.0_qp))) then
            defined = .false.
            return
        end if
        v = p/q
    end function exact_value

end module fortsym_rewrite_check
