module fortsym_inequality
    ! Exact inequality reduction for the symbolic equation owner.
    !
    ! This module deliberately owns the decision rather than teaching the
    ! Python adapter how to inspect polynomial coefficients. A residual of
    ! degree at most one over exact compact rationals is solved directly; a
    ! polynomial of higher degree or a rational function goes to the sign
    ! chart below.  The result is an And of two native
    ! relational bounds, so it remains an ordinary expression and does not
    ! introduce a second interval representation.
    use, intrinsic :: iso_fortran_env, only: int64
    use fortsym_arena, only: arena_t, NK_FUNC, NK_SYM, NK_INT, NK_RAT
    use fortsym_expr, only: expr_t, is_valid, sym, func, real_expr, operator(-), &
        operator(/)
    use fortsym_engine, only: engine_result_t, VERDICT_TRUE
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use fortsym_poly, only: poly_exponent, poly_coefficient, poly_together, &
        poly_numerator, poly_denominator, poly_coefficient_list
    use fortsym_relation, only: less, less_equal, equal
    use fortsym_string, only: str_t, chars
    use fortsym_subs, only: subs
    use fortsym_diff, only: diff
    use fortsym_numeric, only: numeric_value
    use fortsym_eval, only: collect_free_symbols
    use fortsym_solve_adapter, only: calculate_solve
    implicit none
    private

    public :: solve_univariate_inequality

contains

    subroutine solve_univariate_inequality(a, expression, variable, result, ok, why)
        type(arena_t), target, intent(inout) :: a
        type(expr_t), intent(in) :: expression, variable
        type(expr_t), intent(out) :: result
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: residual, degree, constant, slope, root
        type(engine_result_t) :: simplified
        type(native_engine_t) :: engine
        character(:), allocatable :: relation_name, coefficient_why
        integer :: degree_value, slope_sign, constant_sign
        logical :: coefficient_ok

        result = expression
        ok = .false.
        why = ""
        if (.not. is_valid(expression) .or. .not. is_valid(variable)) then
            why = "inequality: invalid expression"
            return
        end if
        if (.not. associated(expression%a, a) .or. &
                .not. associated(variable%a, a)) then
            why = "inequality: expressions belong to different arenas"
            return
        end if
        if (variable%kind() /= NK_SYM) then
            why = "inequality variable must be a symbol"
            return
        end if
        if (expression%kind() /= NK_FUNC .or. expression%nargs() /= 2) then
            why = "inequality requires one relational expression"
            return
        end if
        relation_name = chars(expression%name())
        select case (relation_name)
        case ("Greater", "GreaterEqual", "Less", "LessEqual")
        case default
            why = "inequality relation must be <, <=, >, or >="
            return
        end select

        residual = expression%arg(1) - expression%arg(2)
        call poly_exponent(a, residual, variable, degree, coefficient_ok, &
            coefficient_why)
        if (coefficient_ok) coefficient_ok = exact_integer(a, degree, degree_value)
        if (.not. coefficient_ok) then
            call sign_chart(expression, variable, result, ok, why)
            if (.not. ok) why = "inequality: "//why
            return
        end if
        if (degree_value > 1) then
            call sign_chart(expression, variable, result, ok, why)
            if (.not. ok) why = "inequality: "//why
            return
        end if

        call poly_coefficient(a, residual, variable, 0, constant, &
            coefficient_ok, coefficient_why)
        if (.not. coefficient_ok) then
            why = "inequality: "//coefficient_why
            return
        end if
        call exact_sign(a, constant, constant_sign, coefficient_ok)
        if (.not. coefficient_ok) then
            why = "inequality: coefficients must be exact compact rationals"
            return
        end if

        if (degree_value <= 0) then
            call constant_relation(a, relation_name, constant_sign, result, ok, why)
            return
        end if

        call poly_coefficient(a, residual, variable, 1, slope, coefficient_ok, &
            coefficient_why)
        if (.not. coefficient_ok) then
            why = "inequality: "//coefficient_why
            return
        end if
        call exact_sign(a, slope, slope_sign, coefficient_ok)
        if (.not. coefficient_ok .or. slope_sign == 0) then
            why = "inequality: affine slope must be a nonzero exact rational"
            return
        end if
        root = (-constant)/slope
        engine = make_native_engine(a)
        simplified = engine%simplify(root)
        if (simplified%ok) root = simplified%value
        call affine_result(a, relation_name, slope_sign, root, variable, result)
        ok = .true.
    end subroutine solve_univariate_inequality

    subroutine constant_relation(a, relation_name, sign, result, ok, why)
        type(arena_t), target, intent(inout) :: a
        character(*), intent(in) :: relation_name
        integer, intent(in) :: sign
        type(expr_t), intent(out) :: result
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        logical :: truth

        select case (relation_name)
        case ("Greater")
            truth = sign > 0
        case ("GreaterEqual")
            truth = sign >= 0
        case ("Less")
            truth = sign < 0
        case ("LessEqual")
            truth = sign <= 0
        case default
            result = expression_false(a)
            ok = .false.
            why = "inequality: unsupported relation"
            return
        end select
        if (truth) then
            result = expression_true(a)
        else
            result = expression_false(a)
        end if
        ok = .true.
        why = ""
    end subroutine constant_relation

    subroutine affine_result(a, relation_name, slope_sign, root, variable, result)
        type(arena_t), target, intent(inout) :: a
        character(*), intent(in) :: relation_name
        integer, intent(in) :: slope_sign
        type(expr_t), intent(in) :: root, variable
        type(expr_t), intent(out) :: result
        type(expr_t) :: lower, upper, infinity, negative_infinity

        infinity = expression_constant(a, "oo")
        negative_infinity = -infinity
        if (slope_sign > 0) then
            select case (relation_name)
            case ("Greater")
                lower = less(root, variable)
                upper = less(variable, infinity)
            case ("GreaterEqual")
                lower = less_equal(root, variable)
                upper = less(variable, infinity)
            case ("Less")
                lower = less(negative_infinity, variable)
                upper = less(variable, root)
            case default ! LessEqual
                lower = less(negative_infinity, variable)
                upper = less_equal(variable, root)
            end select
        else
            select case (relation_name)
            case ("Greater")
                lower = less(negative_infinity, variable)
                upper = less(variable, root)
            case ("GreaterEqual")
                lower = less(negative_infinity, variable)
                upper = less_equal(variable, root)
            case ("Less")
                lower = less(root, variable)
                upper = less(variable, infinity)
            case default ! LessEqual
                lower = less_equal(root, variable)
                upper = less(variable, infinity)
            end select
        end if
        result = binary_function(a, "And", lower, upper)
    end subroutine affine_result

    logical function exact_integer(a, expression, value) result(ok)
        type(arena_t), intent(in) :: a
        type(expr_t), intent(in) :: expression
        integer, intent(out) :: value
        integer(int64) :: raw

        ok = .false.
        value = 0
        if (expression%kind() /= NK_INT) return
        raw = a%num_of(expression%id)
        if (raw > int(huge(0), int64) .or. raw < -int(huge(0), int64)-1_int64) return
        value = int(raw)
        ok = .true.
    end function exact_integer

    subroutine exact_sign(a, expression, sign, ok)
        type(arena_t), intent(in) :: a
        type(expr_t), intent(in) :: expression
        integer, intent(out) :: sign
        logical, intent(out) :: ok
        integer(int64) :: numerator

        sign = 0
        ok = .false.
        select case (expression%kind())
        case (NK_INT, NK_RAT)
            numerator = a%num_of(expression%id)
            sign = merge(1, -1, numerator > 0)
            if (numerator == 0) sign = 0
            ok = .true.
        case default
            return
        end select
    end subroutine exact_sign

    function expression_constant(a, name) result(value)
        type(arena_t), target, intent(inout) :: a
        character(*), intent(in) :: name
        type(expr_t) :: value

        value%a => a
        value%id = a%const(name)
        value%generation = a%generation_value()
    end function expression_constant

    function expression_true(a) result(value)
        type(arena_t), target, intent(inout) :: a
        type(expr_t) :: value
        value = expression_constant(a, "True")
    end function expression_true

    function expression_false(a) result(value)
        type(arena_t), target, intent(inout) :: a
        type(expr_t) :: value
        value = expression_constant(a, "False")
    end function expression_false

    function binary_function(a, name, left, right) result(value)
        type(arena_t), target, intent(inout) :: a
        character(*), intent(in) :: name
        type(expr_t), intent(in) :: left, right
        type(expr_t) :: value
        integer :: ids(2)

        ids(1) = left%id
        ids(2) = right%id
        value%a => a
        value%id = a%func(name, ids)
        value%generation = a%generation_value()
    end function binary_function

    !> Rational inequalities by the sign chart of f = N/D: the real roots of N
    !> and D split the line into open intervals on which f has one sign, read
    !> at one interior point each. A root of N belongs to the set for <= and
    !> >=, a root of D never. Adjacent parts merge into maximal intervals,
    !> returned as Or(And(a < x, x < b), ...) as SymPy prints them. The roots
    !> of N and D, counted with multiplicity, must account for their degrees,
    !> so that no sign change is missed.
    subroutine sign_chart(relation, x, set, ok, why)
        type(expr_t), intent(in) :: relation, x
        type(expr_t), intent(out) :: set
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(native_engine_t) :: eng
        type(expr_t) :: f, together, numerator, denominator
        type(expr_t), allocatable :: points(:), parts(:)
        real(8), allocatable :: values(:)
        logical, allocatable :: is_pole(:), keep_region(:), keep_point(:)
        type(str_t), allocatable :: names(:)
        character(:), allocatable :: head
        integer :: wanted, m, i, j, start
        logical :: strict, open_start

        ok = .false.
        why = ""
        set = sym(x%a, "False")
        eng = make_native_engine(x%a)
        if (relation%kind() /= NK_FUNC .or. relation%nargs() /= 2) then
            why = "not an inequality"
            return
        end if
        head = chars(relation%name())
        select case (head)
        case ("Less");         wanted = -1; strict = .true.
        case ("LessEqual");    wanted = -1; strict = .false.
        case ("Greater");      wanted = 1;  strict = .true.
        case ("GreaterEqual"); wanted = 1;  strict = .false.
        case default
            why = "not an inequality: "//head
            return
        end select
        f = simplified_expr(eng, relation%arg(1) - relation%arg(2))
        call collect_free_symbols(f, names)
        do i = 1, size(names)
            if (chars(names(i)) /= chars(x%name())) then
                why = "the inequality contains a symbol other than "//chars(x%name())
                return
            end if
        end do
        call poly_together(x%a, f, together, ok, why)
        if (.not. ok) then
            why = "not a rational function of "//chars(x%name())//": "//why
            return
        end if
        numerator = simplified_expr(eng, poly_numerator(x%a, together))
        denominator = simplified_expr(eng, poly_denominator(x%a, together))

        allocate (points(0), values(0), is_pole(0))
        call add_real_roots(numerator, .false., ok, why)
        if (.not. ok) return
        call add_real_roots(denominator, .true., ok, why)
        if (.not. ok) return
        m = size(points)
        call sort_points()

        ! Regions 0 .. m between the points, and the points 1 .. m.
        allocate (keep_region(0:m), keep_point(m))
        do i = 0, m
            keep_region(i) = sign_at(region_sample(i)) == wanted
        end do
        do i = 1, m
            keep_point(i) = .not. strict .and. .not. is_pole(i)
        end do
        allocate (parts(0))
        ! Walk region 0, point 1, region 1, ..., point m, region m.
        start = -1
        open_start = .true.
        do i = 0, m
            if (i > 0) call step(keep_point(i), i, .false.)
            call step(keep_region(i), i, .true.)
        end do
        if (start >= 0) call close_interval(m + 1, .false.)
        if (size(parts) == 0) then
            set = sym(x%a, "False")
        else if (size(parts) == 1) then
            set = parts(1)
        else
            set = func("Or", parts)
        end if
        ok = .true.
    contains
        subroutine add_real_roots(p, pole, ok, why)
            type(expr_t), intent(in) :: p
            logical, intent(in) :: pole
            logical, intent(out) :: ok
            character(:), allocatable, intent(out) :: why
            type(expr_t), allocatable :: roots(:), coefficients(:)
            real(8) :: v
            logical :: real_root
            integer :: count, k, total, degree
            ok = .true.
            why = ""
            call poly_coefficient_list(x%a, p, x, coefficients, ok, why)
            if (.not. ok) return
            degree = size(coefficients) - 1
            if (degree == 0) return
            call calculate_solve(x%a, eng, p, x, roots, count, ok, why)
            if (.not. ok) then
                why = "cannot find the roots: "//why
                return
            end if
            total = 0
            do k = 1, count
                total = total + multiplicity(p, roots(k))
                call numeric_value(roots(k), v, real_root, why)
                if (.not. real_root) cycle
                points = [points, roots(k)]
                values = [values, v]
                is_pole = [is_pole, pole]
            end do
            if (total /= degree) then
                ok = .false.
                why = "the roots found do not account for the degree"
            end if
        end subroutine add_real_roots

        integer function multiplicity(p, r) result(mult)
            type(expr_t), intent(in) :: p, r
            type(expr_t) :: derivative
            type(engine_result_t) :: verdict
            mult = 0
            derivative = p
            do while (mult < 64)
                verdict = eng%zero_test(subs(derivative, x, r))
                if (.not. (verdict%ok .and. verdict%verdict == VERDICT_TRUE)) exit
                mult = mult + 1
                derivative = simplified_expr(eng, diff(derivative, x))
            end do
        end function multiplicity

        subroutine sort_points()
            type(expr_t) :: swap_point
            real(8) :: swap_value
            logical :: swap_pole
            integer :: a, b
            do a = 2, size(points)
                b = a
                do while (b > 1)
                    if (values(b - 1) <= values(b)) exit
                    swap_point = points(b); points(b) = points(b - 1); points(b - 1) = swap_point
                    swap_value = values(b); values(b) = values(b - 1); values(b - 1) = swap_value
                    swap_pole = is_pole(b); is_pole(b) = is_pole(b - 1); is_pole(b - 1) = swap_pole
                    b = b - 1
                end do
            end do
        end subroutine sort_points

        real(8) function region_sample(i) result(t)
            integer, intent(in) :: i
            if (size(points) == 0) then
                t = 0.0d0
            else if (i == 0) then
                t = values(1) - 1.0d0
            else if (i == size(points)) then
                t = values(size(points)) + 1.0d0
            else
                t = 0.5d0*(values(i) + values(i + 1))
            end if
        end function region_sample

        integer function sign_at(t) result(s)
            real(8), intent(in) :: t
            real(8) :: v
            logical :: known
            character(:), allocatable :: reason
            call numeric_value(subs(f, x, num_real(t)), v, known, reason)
            s = 0
            if (known .and. v > 0.0d0) s = 1
            if (known .and. v < 0.0d0) s = -1
        end function sign_at

        function num_real(t) result(e)
            real(8), intent(in) :: t
            type(expr_t) :: e
            e = real_expr(x%a, t)
        end function num_real

        !> A region (after point i) or the point i itself, kept or not.
        subroutine step(keep, i, region)
            logical, intent(in) :: keep, region
            integer, intent(in) :: i
            if (keep) then
                if (start < 0) then
                    start = i
                    open_start = region
                end if
            else if (start >= 0) then
                ! A region not kept ends the interval open at point i; a point
                ! not kept ends it open there too.
                call close_interval(i, .false.)
            end if
            if (.not. keep .and. region .and. start < 0) return
        end subroutine step

        !> Closes the interval from point start (or -oo) to point i (or +oo).
        subroutine close_interval(i, closed_end)
            integer, intent(in) :: i
            logical, intent(in) :: closed_end
            type(expr_t) :: lower, upper, condition
            logical :: has_lower, has_upper, lower_closed, upper_closed
            integer :: last
            has_lower = .not. (start == 0 .and. open_start)
            lower_closed = .not. open_start
            ! The interval ends at point i when point i is not kept, so its
            ! last part is region i - 1 (open at point i) or point i - ... .
            last = i
            has_upper = last <= size(points)
            upper_closed = closed_end
            if (has_upper .and. last >= 1) then
                if (keep_point(last)) upper_closed = .true.
            end if
            if (has_lower) lower = points(start)
            if (has_upper) upper = points(last)
            if (has_lower .and. has_upper .and. start == last .and. .not. open_start) then
                condition = equal(x, lower)
            else if (has_lower .and. has_upper) then
                condition = func("And", [relation_of(lower, x, lower_closed), &
                    relation_of(x, upper, upper_closed)])
            else if (has_lower) then
                condition = relation_of(lower, x, lower_closed)
            else if (has_upper) then
                condition = relation_of(x, upper, upper_closed)
            else
                condition = sym(x%a, "True")
            end if
            parts = [parts, condition]
            start = -1
        end subroutine close_interval
    end subroutine sign_chart

    function relation_of(left, right, closed) result(r)
        type(expr_t), intent(in) :: left, right
        logical, intent(in) :: closed
        type(expr_t) :: r
        if (closed) then
            r = less_equal(left, right)
        else
            r = less(left, right)
        end if
    end function relation_of

    function simplified_expr(eng, e) result(s)
        type(native_engine_t), intent(inout) :: eng
        type(expr_t), intent(in) :: e
        type(expr_t) :: s
        type(engine_result_t) :: r
        r = eng%simplify(e)
        s = e
        if (r%ok) s = r%value
    end function simplified_expr

end module fortsym_inequality
