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
!>
!> `check_statements` applies the same test to the printed statements, read
!> back with the Fortran parser, so that common subexpressions, temporary
!> names, ordering and printing are checked as well.
module fortsym_rewrite_check
    use, intrinsic :: iso_fortran_env, only: real128, int64
    use fortsym_arena, only: arena_t, NK_INT, NK_RAT, NK_REAL, NK_SYM, NK_CONST, &
        NK_ADD, NK_MUL, NK_POW, NK_FUNC, NK_BIG_INT, NK_BIG_RAT
    use fortsym_expr, only: expr_t
    use fortsym_string, only: str_t, str, chars
    use fortsym_dialect, only: dialect, DIA_FORTRAN
    use fortsym_parse, only: parse_expr_in
    implicit none
    private

    public :: check_rewrite, check_rewrites, check_statements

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

    !> Values of the names assigned by printed statements. `def` maps a
    !> symbol node to the statement that assigns it, `from` and `to` map
    !> emitted input names back to the names of the original expression.
    type :: env_t
        logical :: active = .false.
        integer, allocatable :: def(:)
        type(probe_t), allocatable :: val(:)
        integer :: current = 0
        type(str_t), allocatable :: from(:), to(:)
        character(:), allocatable :: early
    end type env_t

contains

    !> Whether `after` has the value of `before` at the probe points. `message`
    !> names the output and the point of the first difference.
    subroutine check_rewrite(before, after, output, ok, message)
        type(expr_t), intent(in) :: before, after
        character(*), intent(in) :: output
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message

        call check_rewrites([before], [after], [str(output)], ok, message)
    end subroutine check_rewrite

    !> `check_rewrite` for every output of a kernel. The outputs share their
    !> arenas, so one table of node values per arena and point serves all.
    subroutine check_rewrites(before, after, outputs, ok, message)
        type(expr_t), intent(in) :: before(:), after(:)
        type(str_t), intent(in) :: outputs(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(probe_t), allocatable :: memo_b(:), memo_a(:)
        type(probe_t) :: pb, pa
        type(env_t) :: none
        integer :: point, k

        ok = .true.
        message = ""
        if (size(before) == 0) return
        do point = 1, N_POINTS
            do k = 1, size(before)
                call table_for(before(k), before(1), memo_b)
                call table_for(after(k), after(1), memo_a)
                pb = probe(before(k)%a, before(k)%id, point, memo_b, none)
                pa = probe(after(k)%a, after(k)%id, point, memo_a, none)
                if (.not. agree(pb, pa, .true.)) then
                    message = "kernel emitter: rewriting changed the value of output "// &
                        difference(chars(outputs(k)), point, pb, pa)
                    ok = .false.
                    return
                end if
            end do
            deallocate (memo_b, memo_a)
        end do
    end subroutine check_rewrites

    !> A table of node values for `e`, kept while `e` lies in the arena of
    !> `first` and the table is still that arena's.
    subroutine table_for(e, first, memo)
        type(expr_t), intent(in) :: e, first
        type(probe_t), allocatable, intent(inout) :: memo(:)

        if (allocated(memo)) then
            if (associated(e%a, first%a) .and. size(memo) == e%a%size()) return
            deallocate (memo)
        end if
        allocate (memo(e%a%size()))
    end subroutine table_for

    !> Whether the printed `statements` give each output `targets(k)` the
    !> value of `roots(k)`, the expression before any rewrite. Inputs renamed
    !> on emission are mapped back through `from` and `to`. Statements the
    !> parser cannot read, repeated assignments and outputs without a value
    !> are skipped. A name read before its assignment is refused.
    subroutine check_statements(roots, targets, statements, from, to, ok, message)
        type(expr_t), intent(in) :: roots(:)
        type(str_t), intent(in) :: targets(:), from(:), to(:)
        character(*), intent(in) :: statements
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(arena_t), target :: a
        type(expr_t) :: e
        type(env_t) :: env, none
        type(str_t), allocatable :: lhs(:), rhs(:)
        type(probe_t), allocatable :: memo(:), memo_b(:)
        type(probe_t) :: pb
        integer, allocatable :: rhs_id(:), lhs_id(:), const_id(:), target_id(:), target_of(:)
        integer :: n, i, k, point
        logical :: parsed, shared
        character(:), allocatable :: parse_message

        ok = .true.
        message = ""
        call split_statements(statements, lhs, rhs, n)
        if (n == 0) return
        call a%init()
        allocate (rhs_id(n), lhs_id(n), target_of(size(roots)))
        do i = 1, n
            e = parse_expr_in(a, chars(rhs(i)), dialect(DIA_FORTRAN), parsed, &
                parse_message)
            if (.not. parsed) return
            rhs_id(i) = e%id
        end do
        ! Interned names make a repeated assignment and an output's statement
        ! a table lookup by symbol node.
        allocate (const_id(n), source=0)
        do i = 1, n
            lhs_id(i) = a%sym(chars(lhs(i)))
            select case (chars(lhs(i)))
            case ("e", "i", "pi", "oo", "zoo", "nan")
                const_id(i) = a%const(chars(lhs(i)))
            end select
        end do
        allocate (target_id(size(roots)))
        do k = 1, size(roots)
            target_id(k) = a%sym(chars(targets(k)))
        end do
        allocate (env%def(a%size()), source=0)
        allocate (env%val(n))
        do i = 1, n
            if (env%def(lhs_id(i)) /= 0) return
            env%def(lhs_id(i)) = i
            if (const_id(i) > 0) env%def(const_id(i)) = i
        end do
        do k = 1, size(roots)
            target_of(k) = env%def(target_id(k))
            if (target_of(k) == 0) return
        end do
        env%active = .true.
        env%from = from
        env%to = to
        shared = .true.
        do k = 2, size(roots)
            if (.not. associated(roots(k)%a, roots(1)%a)) shared = .false.
        end do
        do point = 1, N_POINTS
            allocate (memo(a%size()))
            do i = 1, n
                env%current = i
                env%val(i) = probe(a, rhs_id(i), point, memo, env)
                if (allocated(env%early)) then
                    ok = .false.
                    message = "kernel emitter: statement for "//chars(lhs(i))// &
                        " reads "//env%early//" before its assignment"
                    return
                end if
            end do
            deallocate (memo)
            do k = 1, size(roots)
                if (.not. allocated(memo_b)) allocate (memo_b(roots(k)%a%size()))
                pb = probe(roots(k)%a, roots(k)%id, point, memo_b, none)
                if (.not. shared) deallocate (memo_b)
                ! Unknown functions in the printed form leave it without a value.
                if (.not. agree(pb, env%val(target_of(k)), .false.)) then
                    ok = .false.
                    message = "kernel emitter: the printed statements change the value of "// &
                        "output "//difference(chars(targets(k)), point, pb, &
                        env%val(target_of(k)))
                    return
                end if
            end do
            if (allocated(memo_b)) deallocate (memo_b)
        end do
    end subroutine check_statements

    !> Whether `pa` has the value of `pb` within the rounding bounds. Without
    !> a determined value of the original, at a pole or after cancellation,
    !> there is nothing to compare.
    logical function agree(pb, pa, need_value)
        type(probe_t), intent(in) :: pb, pa
        logical, intent(in) :: need_value

        agree = .true.
        if (.not. pb%defined) return
        if (pb%err >= 0.25_qp*abs(pb%v)) return
        if (.not. pa%defined) then
            agree = .not. need_value
        else
            agree = abs(pa%v - pb%v) <= 8*(pa%err + pb%err) + tiny(1.0_qp)
        end if
    end function agree

    function difference(output, point, pb, pa) result(text)
        character(*), intent(in) :: output
        integer, intent(in) :: point
        type(probe_t), intent(in) :: pb, pa
        character(:), allocatable :: text
        character(32) :: vb, va

        write (vb, '(es24.16)') pb%v
        if (pa%defined) then
            write (va, '(es24.16)') pa%v
        else
            va = "no value"
        end if
        text = trim(output)//" at probe point "//achar(iachar('0') + point)// &
            ": "//trim(adjustl(vb))//" before, "//trim(adjustl(va))//" after"
    end function difference

    !> Assignments `name = expression` of printed code, with continuation
    !> lines joined. Breaks fall between tokens, so a blank joins them.
    subroutine split_statements(text, lhs, rhs, n)
        character(*), intent(in) :: text
        type(str_t), allocatable, intent(out) :: lhs(:), rhs(:)
        integer, intent(out) :: n
        character(:), allocatable :: line, statement
        integer :: start, stop_at, eq, lines

        lines = 1
        do start = 1, len(text)
            if (text(start:start) == new_line("a")) lines = lines + 1
        end do
        allocate (lhs(lines), rhs(lines))
        n = 0
        statement = ""
        start = 1
        do while (start <= len(text))
            stop_at = index(text(start:), new_line("a"))
            if (stop_at == 0) then
                stop_at = len(text) + 1
            else
                stop_at = start + stop_at - 1
            end if
            line = trim(adjustl(text(start:stop_at - 1)))
            start = stop_at + 1
            if (len(line) == 0) cycle
            if (line(1:1) == "!") cycle
            if (line(len(line):) == "&") then
                statement = statement//line(:len(line) - 1)//" "
                cycle
            end if
            statement = statement//line
            eq = index(statement, " = ")
            if (eq > 1) then
                n = n + 1
                lhs(n) = str(trim(statement(:eq - 1)))
                rhs(n) = str(statement(eq + 3:))
            end if
            statement = ""
        end do
        lhs = lhs(:n)
        rhs = rhs(:n)
    end subroutine split_statements

    !> The value of a symbol at a probe point, from its name alone so that
    !> both arenas agree: 0.6 to 1.6 in magnitude, distinct for distinct
    !> names in practice, positive at the first point and of either sign at
    !> the others. Fortran names ignore case, so the value does too.
    function symbol_value(name, point) result(v)
        character(*), intent(in) :: name
        integer, intent(in) :: point
        real(qp) :: v
        integer(int64) :: h
        integer :: k, c

        h = 1469598103_int64 + 7919_int64*point
        do k = 1, len(name)
            c = iachar(name(k:k))
            if (c >= iachar("A") .and. c <= iachar("Z")) c = c + 32
            h = modulo(h*31_int64 + c, 2147483647_int64)
        end do
        v = 0.6_qp + real(h, qp)/2147483647
        if (point > 1 .and. modulo(h, 2_int64) == 1) v = -v
    end function symbol_value

    !> Every number carries the rounding to binary64 that the fast form may
    !> apply to it: a*(2**64 + 1)/2**64 is emitted as a.
    recursive function probe(a, id, point, memo, env) result(p)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id, point
        type(probe_t), intent(inout) :: memo(:)
        type(env_t), intent(inout) :: env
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
            p = name_probe(id, chars(a%name_of(id)), point, env)
        case (NK_CONST)
            ! Fortran has no constants e, i or pi, so in printed code these
            ! names are variables.
            if (env%active) then
                p = name_probe(id, chars(a%name_of(id)), point, env)
            else
            select case (chars(a%name_of(id)))
            case ("pi")
                p%v = PI_QP
            case ("e", "E")
                p%v = E_QP
            case default
                p%defined = .false.
            end select
            p%err = EPS128*abs(p%v)
            end if
        case (NK_ADD)
            p%v = 0.0_qp
            do k = 1, a%nargs_of(id)
                q = probe(a, a%arg_of(id, k), point, memo, env)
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
                q = probe(a, a%arg_of(id, k), point, memo, env)
                if (.not. q%defined) then
                    p%defined = .false.
                    exit
                end if
                rest = p%v
                p%v = p%v*q%v
                p%err = abs(rest)*q%err + abs(q%v)*p%err + EPS128*abs(p%v)
            end do
        case (NK_POW)
            p = power_probe(a, id, point, memo, env)
        case (NK_FUNC)
            p = function_probe(a, id, point, memo, env)
        case default
            p%defined = .false.
        end select
        if (p%defined) then
            if (.not. (abs(p%v) <= huge(1.0_qp)/4)) p%defined = .false.
        end if
        p%known = .true.
        if (id <= size(memo)) memo(id) = p
    end function probe

    !> An input symbol, or in printed code a name assigned by an earlier
    !> statement.
    function name_probe(id, name, point, env) result(p)
        integer, intent(in) :: id, point
        character(*), intent(in) :: name
        type(env_t), intent(inout) :: env
        type(probe_t) :: p
        integer :: j, k

        if (env%active) then
            j = 0
            if (id <= size(env%def)) j = env%def(id)
            if (j > 0 .and. j >= env%current) then
                env%early = name
                return
            end if
            if (j > 0) then
                p = env%val(j)
                return
            end if
            do k = 1, size(env%from)
                if (chars(env%from(k)) == name) then
                    p%v = symbol_value(chars(env%to(k)), point)
                    p%defined = .true.
                    return
                end if
            end do
        end if
        p%v = symbol_value(name, point)
        p%defined = .true.
    end function name_probe

    recursive function power_probe(a, id, point, memo, env) result(p)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id, point
        type(probe_t), intent(inout) :: memo(:)
        type(env_t), intent(inout) :: env
        type(probe_t) :: p, base, expo
        integer :: n

        p%defined = .false.
        base = probe(a, a%arg_of(id, 1), point, memo, env)
        expo = probe(a, a%arg_of(id, 2), point, memo, env)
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
    recursive function function_probe(a, id, point, memo, env) result(p)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id, point
        type(probe_t), intent(inout) :: memo(:)
        type(env_t), intent(inout) :: env
        type(probe_t) :: p, x
        real(qp) :: h, up, down
        character(:), allocatable :: name
        logical :: inside

        p%defined = .false.
        if (a%nargs_of(id) /= 1) return
        name = chars(a%name_of(id))
        x = probe(a, a%arg_of(id, 1), point, memo, env)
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
