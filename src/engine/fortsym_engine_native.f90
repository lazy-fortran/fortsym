module fortsym_engine_native
    ! Native Fortran algebra over fortsym's hash-consed expression DAG.
    !
    ! Exact scalar operations use checked int64 arithmetic when possible and
    ! promote to the bounded FLINT bridge on overflow.  The engine also covers
    ! collection of like terms and integer powers, bounded polynomial expansion,
    ! mechanical differentiation, and conservative zero decisions. Unsupported
    ! forms remain expressions and zero_test returns UNKNOWN.
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use fortsym_string, only: str_t, str, chars
    use fortsym_context, only: current_arena
    use fortsym_arena, only: arena_t, NK_INT, NK_RAT, NK_REAL, &
        NK_CONST, NK_ADD, NK_MUL, NK_POW, NK_FUNC, NK_SYM, NK_BIG_INT, NK_BIG_RAT, &
        NK_ALGEBRAIC
    use fortsym_expr, only: expr_t, num, algebraic_expr, operator(+), operator(-), &
        operator(*), &
        operator(/), operator(**), operator(==)
    use fortsym_exact, only: exact_add, exact_mul, exact_pow
    use fortsym_algebraic, only: algebraic_i, algebraic_add, algebraic_sub, &
        algebraic_from_re_im, algebraic_mul, algebraic_pow, algebraic_signs
    use fortsym_assume, only: assumption_context_t, FACT_REAL, FACT_ZERO, &
        FACT_NEGATIVE, FACT_NONPOSITIVE, FACT_POSITIVE, FACT_NONNEGATIVE, &
        FACT_NONZERO
    use fortsym_diff, only: diff_expr => diff
    use fortsym_subs, only: subs
    use fortsym_poly, only: poly_together, poly_cancel, poly_factor, &
        poly_numerator, poly_denominator, poly_radical_zero
    use fortsym_trigrewrite, only: trig_to_exp
    use fortsym_series_guard, only: contains_nonfinite, contains_singular_power, &
        contains_opaque_derivative, series_refusal
    use fortsym_series_compose, only: compose_series
    use fortsym_sign, only: implied_fact
    use fortsym_engine, only: engine_t, engine_result_t, resource_limit_t, &
        resource_exceeded, resource_visit, resource_failure, wall_seconds, &
        VERDICT_UNKNOWN, VERDICT_TRUE, VERDICT_FALSE, CAP_ZERO_TEST, &
        CAP_SIMPLIFY, CAP_FACTOR, CAP_DIFF, CAP_EXPAND, CAP_SOLVE, CAP_SERIES
    implicit none
    private

    public :: native_engine_t, make_native_engine

    !> make_native_engine(arena[, assumptions]), or without an arena for the
    !> current context (fortsym_context).
    interface make_native_engine
        module procedure make_native_engine_in, make_native_engine_here
    end interface make_native_engine

    integer, parameter :: dp = real64
    integer(int64), parameter :: MAX_I64 = huge(0_int64)
    integer(int64), parameter :: MIN_I64 = -huge(0_int64) - 1_int64
    integer(int64), parameter :: MAX_EXPAND_POWER = 32_int64
    integer(int64), parameter :: MAX_EXPAND_TERMS = 100000_int64
    integer(int64), parameter :: MAX_NATIVE_LEGENDRE_DEGREE = 16_int64
    integer(int64), parameter :: MAX_EXACT_FACTORIAL_ORDER = 1000_int64
    integer, parameter :: DIFF_CACHE_SIZE = 1024
    integer, parameter :: DOMAIN_NONE = 0
    integer, parameter :: DOMAIN_OO = 1
    integer, parameter :: DOMAIN_ZOO = 2

    type :: exact_coefficient_t
        logical :: compact = .true.
        logical :: algebraic = .false.
        logical :: zero = .false.
        logical :: one = .false.
        integer(int64) :: numerator = 0_int64
        integer(int64) :: denominator = 1_int64
        integer :: id = 0
        type(str_t) :: algebraic_text
    end type exact_coefficient_t

    type, extends(engine_t) :: native_engine_t
        type(arena_t), pointer :: home => null()
        type(assumption_context_t), pointer :: assumptions => null()
        integer, allocatable :: simplify_cache(:)
        integer(int64) :: simplify_cache_generation = -1_int64
        integer, allocatable :: factor_cache(:)
        integer(int64) :: factor_cache_generation = -1_int64
        integer, allocatable :: expand_cache(:)
        integer(int64) :: expand_cache_generation = -1_int64
        integer, allocatable :: simplify_memo(:)
        integer, allocatable :: simplify_stamp(:)
        integer(int64) :: simplify_epoch = 0_int64
        integer, allocatable :: expand_memo(:)
        integer, allocatable :: expand_stamp(:)
        integer(int64) :: expand_epoch = 0_int64
        integer, allocatable :: diff_cache_expression(:)
        integer, allocatable :: diff_cache_variable(:)
        integer, allocatable :: diff_cache_result(:)
        integer(int64) :: diff_cache_generation = -1_int64
    contains
        procedure :: zero_test => native_zero_test
        procedure :: simplify => native_simplify
        procedure :: factor => native_factor
        procedure :: diff => native_diff
        procedure :: expand => native_expand
        procedure :: series => native_series
        procedure :: series_coeff => native_series_coeff
        procedure :: laurent_series => native_laurent_series
        procedure :: solve => native_solve
    end type native_engine_t

    ! The base that stands for exp in power_parts: no node has id 0.
    integer, parameter :: exp_base = 0

contains

    function make_native_engine_in(home, assumptions) result(eng)
        type(arena_t), target, intent(inout) :: home
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(native_engine_t)                :: eng

        eng%name = str("native")
        eng%available = .true.
        eng%in_process = .true.
        eng%caps = CAP_ZERO_TEST + CAP_SIMPLIFY + CAP_FACTOR + CAP_DIFF + &
            CAP_EXPAND + CAP_SERIES + CAP_SOLVE
        eng%home => home
        if (present(assumptions)) eng%assumptions => assumptions
    end function make_native_engine_in

    function make_native_engine_here(assumptions) result(eng)
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(native_engine_t) :: eng

        eng = make_native_engine_in(current_arena(), assumptions)
    end function make_native_engine_here

    !> The simplified expression: like terms collected, cancellations and the
    !> other rewrites of simplify_core, then sin(u)**2 + cos(u)**2 reduced.
    function native_simplify(self, e, limit) result(r)
        class(native_engine_t), intent(inout) :: self
        type(expr_t),           intent(in)    :: e
        type(resource_limit_t), intent(in), optional :: limit
        type(engine_result_t)                 :: r
        type(engine_result_t) :: again
        type(expr_t) :: reduced
        integer :: round

        r = simplify_core(self, e, limit)
        ! A reduced sum can enable cancellations, such as r**2/r**2, which
        ! need the full simplifier again. Each round removes squares, and three
        ! rounds bound the work.
        do round = 1, 3
            if (.not. r%ok) return
            if (.not. associated(r%value%a, self%home)) return
            call reset_workspace(self%simplify_memo, self%simplify_stamp, &
                self%simplify_epoch, r%value%a%size())
            reduced = r%value
            reduced%id = pythagorean_tree(r%value%a, r%value%id, self%simplify_memo, &
                self%simplify_stamp, self%simplify_epoch)
            if (reduced%id == r%value%id) exit
            again = simplify_core(self, reduced, limit)
            if (.not. again%ok) exit
            r%value = again%value
            if (again%conditional) then
                r%conditional = .true.
                r%condition = again%condition
            end if
        end do
        if (r%ok) call smallest_trig_form(self, r, limit)
    end function native_simplify

    !> Replaces r%value by the smallest of the forms with cos(u)**2 written
    !> as 1 - sin(u)**2, with sin(u)**2 written as 1 - cos(u)**2, and with
    !> tan(u) written as sin(u)/cos(u), each expanded and simplified, when one
    !> has fewer operations: 2*sin(x)**2 + cos(x)**2 becomes sin(x)**2 + 1 and
    !> tan(x)*cos(x) becomes sin(x). Only expressions with sin, cos or tan of
    !> at most max_trig_nodes nodes are tried, which bounds the extra work.
    subroutine smallest_trig_form(self, r, limit)
        class(native_engine_t), intent(inout) :: self
        type(engine_result_t), intent(inout) :: r
        type(resource_limit_t), intent(in), optional :: limit
        integer, parameter :: max_trig_nodes = 200
        ! Expanding products of trigonometric sums grows multinomially: each
        ! expansion and simplification here visits at most this many nodes.
        integer(int64), parameter :: trig_budget = 5000_int64
        ! Only expressions whose expansion has at most this many terms are
        ! expanded, so the pass costs little next to the simplification.
        integer(int64), parameter :: max_trig_terms = 64_int64
        type(resource_limit_t) :: budget
        type(engine_result_t) :: expanded, candidate
        type(expr_t) :: rewritten
        type(arena_t), pointer :: a
        integer, allocatable :: memo(:)
        integer :: mode, best_count, count

        if (.not. associated(r%value%a, self%home)) return
        a => r%value%a
        if (a%node_count(r%value%id) > max_trig_nodes) return
        ! Operations, not nodes: a form with fewer shared nodes can still
        ! cost more in generated code.
        best_count = a%operation_count(r%value%id)
        if (.not. has_trig(a, r%value%id)) return
        budget%max_nodes = trig_budget
        expanded%value = r%value
        if (expanded_terms(a, r%value%id) <= max_trig_terms) then
            expanded = native_expand(self, r%value, budget)
            if (.not. expanded%ok) expanded%value = r%value
        end if
        do mode = 1, 3
            allocate (memo(a%size()), source=0)
            rewritten = expanded%value
            rewritten%id = trig_rewrite(a, expanded%value%id, mode, memo)
            deallocate (memo)
            if (rewritten%id == expanded%value%id) cycle
            if (mode /= 3) then
                if (expanded_terms(a, rewritten%id) > max_trig_terms) cycle
                candidate = native_expand(self, rewritten, budget)
                if (.not. candidate%ok) cycle
                rewritten = candidate%value
            end if
            candidate = simplify_core(self, rewritten, budget)
            if (.not. candidate%ok) cycle
            count = a%operation_count(candidate%value%id)
            if (count < best_count) then
                best_count = count
                r%value = candidate%value
            end if
        end do
    end subroutine smallest_trig_form

    !> An upper bound on the number of terms of the expansion of id, capped
    !> at huge/2: sums add, products multiply and n-th powers raise to n.
    recursive function expanded_terms(a, id) result(n)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        integer(int64) :: n, m
        integer(int64), parameter :: cap = huge(0_int64)/2_int64
        integer :: k
        integer(int64) :: e

        n = 1_int64
        select case (a%kind_of(id))
        case (NK_ADD)
            n = 0_int64
            do k = 1, a%nargs_of(id)
                n = min(cap, n + expanded_terms(a, a%arg_of(id, k)))
            end do
        case (NK_MUL)
            do k = 1, a%nargs_of(id)
                m = expanded_terms(a, a%arg_of(id, k))
                if (m > 0 .and. n > cap/m) then
                    n = cap
                    return
                end if
                n = n*m
            end do
        case (NK_POW)
            if (a%kind_of(a%arg_of(id, 2)) /= NK_INT) return
            e = a%num_of(a%arg_of(id, 2))
            if (e <= 1_int64) return
            m = expanded_terms(a, a%arg_of(id, 1))
            do k = 1, int(min(e, 64_int64))
                if (n > cap/m) then
                    n = cap
                    return
                end if
                n = n*m
            end do
        end select
    end function expanded_terms

    recursive logical function has_trig(a, id) result(yes)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        integer :: k
        yes = .false.
        if (a%kind_of(id) == NK_FUNC) then
            select case (chars(a%name_of(id)))
            case ("sin", "cos", "tan")
                yes = .true.
                return
            end select
        end if
        select case (a%kind_of(id))
        case (NK_ADD, NK_MUL, NK_POW, NK_FUNC)
            do k = 1, a%nargs_of(id)
                if (has_trig(a, a%arg_of(id, k))) then
                    yes = .true.
                    return
                end if
            end do
        end select
    end function has_trig

    !> `id` with cos(u)**(2m) -> (1 - sin(u)**2)**m (mode 1), sin(u)**(2m) ->
    !> (1 - cos(u)**2)**m (mode 2) or tan(u) -> sin(u)*cos(u)**(-1) (mode 3).
    recursive function trig_rewrite(a, id, mode, memo) result(out)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: id, mode
        integer, intent(inout) :: memo(:)
        integer :: out
        integer, allocatable :: children(:)
        integer :: k, base, exponent, inner, square, half
        logical :: changed
        character(3) :: from, to

        if (id <= size(memo)) then
            if (memo(id) /= 0) then
                out = memo(id)
                return
            end if
        end if
        out = id
        select case (mode)
        case (1)
            from = "cos"; to = "sin"
        case (2)
            from = "sin"; to = "cos"
        case default
            from = "tan"; to = ""
        end select
        select case (a%kind_of(id))
        case (NK_ADD, NK_MUL, NK_POW, NK_FUNC)
            allocate (children(a%nargs_of(id)))
            changed = .false.
            do k = 1, a%nargs_of(id)
                children(k) = trig_rewrite(a, a%arg_of(id, k), mode, memo)
                if (children(k) /= a%arg_of(id, k)) changed = .true.
            end do
            select case (a%kind_of(id))
            case (NK_ADD)
                if (changed) out = a%add(children)
            case (NK_MUL)
                if (changed) out = a%mul(children)
            case (NK_POW)
                base = a%arg_of(id, 1)
                exponent = a%arg_of(id, 2)
                if (mode /= 3 .and. is_trig_of(a, base, from) .and. &
                    a%kind_of(exponent) == NK_INT) then
                    if (a%num_of(exponent) >= 2_int64 .and. &
                        mod(a%num_of(exponent), 2_int64) == 0_int64) then
                        inner = children(1)
                        inner = a%arg_of(inner, 1)
                        square = a%pow(a%func(trim(to), [inner]), a%int(2_int64))
                        out = a%add([a%int(1_int64), a%mul([a%int(-1_int64), square])])
                        half = int(a%num_of(exponent)/2_int64)
                        if (half > 1) out = a%pow(out, a%int(int(half, int64)))
                    else if (changed) then
                        out = a%pow(children(1), children(2))
                    end if
                else if (changed) then
                    out = a%pow(children(1), children(2))
                end if
            case (NK_FUNC)
                ! A constant argument stays: tan(pi/2) is a pole, not 1/0.
                if (mode == 3 .and. is_trig_of(a, id, "tan") .and. &
                    has_symbol(a, children(1))) then
                    out = a%mul([a%func("sin", children), &
                        a%pow(a%func("cos", children), a%int(-1_int64))])
                else if (changed) then
                    out = a%func(chars(a%name_of(id)), children)
                end if
            end select
        end select
        if (id <= size(memo)) memo(id) = out
    end function trig_rewrite

    recursive logical function has_symbol(a, id) result(yes)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        integer :: k
        yes = a%kind_of(id) == NK_SYM
        if (yes) return
        select case (a%kind_of(id))
        case (NK_ADD, NK_MUL, NK_POW, NK_FUNC)
            do k = 1, a%nargs_of(id)
                if (has_symbol(a, a%arg_of(id, k))) then
                    yes = .true.
                    return
                end if
            end do
        end select
    end function has_symbol

    logical function is_trig_of(a, id, name) result(yes)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        character(*), intent(in) :: name
        yes = .false.
        if (a%kind_of(id) /= NK_FUNC) return
        if (a%nargs_of(id) /= 1) return
        yes = chars(a%name_of(id)) == name
    end function is_trig_of

    !> `id` with every sum reduced by simplify_sum, bottom up.
    recursive function pythagorean_tree(a, id, memo, stamp, epoch) result(out)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: id
        integer, intent(inout) :: memo(:), stamp(:)
        integer(int64), intent(in) :: epoch
        integer :: out
        integer, allocatable :: children(:)
        integer :: k
        logical :: changed

        if (id <= size(memo)) then
            if (stamp(id) == epoch) then
                out = memo(id)
                return
            end if
        end if
        out = id
        select case (a%kind_of(id))
        case (NK_ADD, NK_MUL, NK_POW, NK_FUNC)
            allocate (children(a%nargs_of(id)))
            changed = .false.
            do k = 1, a%nargs_of(id)
                children(k) = pythagorean_tree(a, a%arg_of(id, k), memo, stamp, epoch)
                if (children(k) /= a%arg_of(id, k)) changed = .true.
            end do
            select case (a%kind_of(id))
            case (NK_ADD)
                out = simplify_sum(a, children)
            case (NK_MUL)
                if (changed) out = a%mul(children)
            case (NK_POW)
                if (changed) out = a%pow(children(1), children(2))
            case (NK_FUNC)
                if (changed) out = a%func(chars(a%name_of(id)), children)
            end select
        end select
        if (id <= size(memo)) then
            memo(id) = out
            stamp(id) = int(epoch)
        end if
    end function pythagorean_tree

    function simplify_core(self, e, limit) result(r)
        class(native_engine_t), intent(inout) :: self
        type(expr_t),           intent(in)    :: e
        type(resource_limit_t), intent(in), optional :: limit
        type(engine_result_t)                 :: r
        integer, allocatable :: contextual_memo(:)
        logical, allocatable :: contextual_done(:)
        integer :: cached_id, simplified_id
        real(dp) :: started
        logical :: refused
        logical :: applied
        logical :: cancel_ok
        logical :: algebraic_ok
        logical :: possible_denominator
        character(:), allocatable :: reason
        character(:), allocatable :: cancel_reason
        type(expr_t) :: simplified_expr, cancelled
        type(resource_limit_t) :: active_limit

        started = wall_seconds()
        r%value = e
        if (.not. present(limit)) then
            if (associated(self%assumptions)) then
                if (associated(e%a, self%home)) then
                    call try_contextual_composition(e%a, e%id, self%assumptions, &
                        simplified_id, applied)
                    if (applied) then
                        r%value%id = simplified_id
                        r%ok = .true.
                        r%seconds = wall_seconds() - started
                        return
                    end if
                end if
            end if
        end if
        call resource_exceeded(e, limit, "simplify", refused, reason)
        if (refused) then
            r%message = str(reason)
            r%seconds = wall_seconds() - started
            return
        end if
        if (present(limit)) active_limit = limit
        active_limit%visited_nodes = 0_int64
        active_limit%exceeded_kind = 0
        possible_denominator = .false.
        if (.not. associated(e%a, self%home)) then
            r%message = str("native: expression belongs to a different arena")
            r%seconds = wall_seconds() - started
            return
        end if
        if (.not. associated(self%assumptions)) then
            call prepare_id_cache(self%simplify_cache, &
                self%simplify_cache_generation, e%a)
            if (self%simplify_cache(e%id) /= 0) then
                cached_id = self%simplify_cache(e%id)
                r%value%id = abs(cached_id)
                r%ok = .true.
                if (cached_id < 0) then
                    r%conditional = .true.
                    r%condition = str( &
                        "cancelled denominator bases must be nonzero")
                end if
                r%seconds = wall_seconds() - started
                return
            end if
        end if

        ! Leaves are already canonical arena nodes. Avoid allocating and
        ! clearing the recursive workspace for the overwhelmingly common
        ! simplify(symbol/number) call; the result and cache entry are exact.
        select case (e%kind())
        case (NK_INT, NK_RAT, NK_REAL, NK_CONST, NK_SYM, NK_BIG_INT, &
                NK_BIG_RAT, NK_ALGEBRAIC)
            r%ok = .true.
            if (.not. associated(self%assumptions)) then
                self%simplify_cache(e%id) = e%id
            end if
            r%seconds = wall_seconds() - started
            return
        end select

        call reset_workspace(self%simplify_memo, self%simplify_stamp, &
            self%simplify_epoch, e%a%size())
        simplified_id = simplify_id(e%a, e%id, self%simplify_memo, &
            self%simplify_stamp, self%simplify_epoch, active_limit)
        if (active_limit%exceeded_kind /= 0) then
            r%message = str(resource_failure("simplify", active_limit))
            r%seconds = wall_seconds() - started
            return
        end if
        call try_algebraic_value(e%a, simplified_id, algebraic_ok)
        if (algebraic_ok) then
            r%value%id = simplified_id
            r%ok = .true.
            if (.not. associated(self%assumptions)) then
                self%simplify_cache(e%id) = simplified_id
            end if
            r%seconds = wall_seconds() - started
            return
        end if
        if (associated(self%assumptions)) then
            allocate (contextual_memo(e%a%size()), source=0)
            allocate (contextual_done(e%a%size()), source=.false.)
            simplified_id = contextual_id(e%a, simplified_id, self%assumptions, &
                contextual_memo, contextual_done, active_limit)
            if (active_limit%exceeded_kind /= 0) then
                r%message = str(resource_failure("simplify", active_limit))
                r%seconds = wall_seconds() - started
                return
            end if
            call reset_workspace(self%simplify_memo, self%simplify_stamp, &
                self%simplify_epoch, e%a%size())
            simplified_id = simplify_id(e%a, simplified_id, &
                self%simplify_memo, self%simplify_stamp, self%simplify_epoch, &
                active_limit)
            if (active_limit%exceeded_kind /= 0) then
                r%message = str(resource_failure("simplify", active_limit))
                r%seconds = wall_seconds() - started
                return
            end if
        end if
        ! Polynomial cancellation is a native candidate, not a replacement
        ! for the bounded recursive simplifier.  Keep it out of limited calls
        ! until it accepts the caller's resource budget, and only retain a
        ! strictly smaller result.
        if (.not. present(limit)) then
            if (e%kind() == NK_ADD .or. e%kind() == NK_MUL .or. &
                e%kind() == NK_POW) then
                simplified_expr = e
                simplified_expr%id = simplified_id
                if (simplified_expr%kind() == NK_ADD .or. &
                    simplified_expr%kind() == NK_MUL .or. &
                    simplified_expr%kind() == NK_POW) then
                    possible_denominator = contains_negative_power(e%a, &
                        simplified_id)
                    if (possible_denominator) then
                        call poly_cancel(e%a, simplified_expr, cancelled, &
                            cancel_ok, cancel_reason)
                        if (cancel_ok) then
                            call reset_workspace(self%simplify_memo, &
                                self%simplify_stamp, self%simplify_epoch, &
                                e%a%size())
                            cancelled%id = simplify_id(e%a, cancelled%id, &
                                self%simplify_memo, self%simplify_stamp, &
                                self%simplify_epoch, active_limit)
                            if (cancelled%node_count() < &
                                simplified_expr%node_count()) then
                                simplified_id = cancelled%id
                            end if
                        end if
                    end if
                    ! Factoring is currently a polynomial candidate only. Do
                    ! not fold rational functions back into products: callers
                    ! such as integration deliberately expose those products
                    ! to Apart.
                    if (.not. possible_denominator .or. &
                        .not. has_symbolic_denominator(e%a, simplified_id)) then
                        simplified_expr = e
                        simplified_expr%id = simplified_id
                        call poly_factor(e%a, simplified_expr, cancelled, &
                            cancel_ok, cancel_reason)
                        if (cancel_ok) then
                            call reset_workspace(self%simplify_memo, &
                                self%simplify_stamp, self%simplify_epoch, &
                                e%a%size())
                            cancelled%id = simplify_id(e%a, cancelled%id, &
                                self%simplify_memo, self%simplify_stamp, &
                                self%simplify_epoch, active_limit)
                            if (cancelled%node_count() < &
                                simplified_expr%node_count()) then
                                simplified_id = cancelled%id
                            end if
                        end if
                    end if
                end if
            end if
        end if
        r%value%id = simplified_id
        r%ok = .true.
        ! set_simplify_condition returns immediately when the canonical root
        ! is unchanged. Calling it here avoids a second full-tree scan of the
        ! original expression; only a changed result needs the domain check.
        call set_simplify_condition(e, simplified_id, r)
        if (.not. associated(self%assumptions)) then
            if (r%conditional) then
                self%simplify_cache(e%id) = -simplified_id
            else
                self%simplify_cache(e%id) = simplified_id
            end if
        end if
        r%seconds = wall_seconds() - started
    end function simplify_core

    function native_factor(self, e, limit) result(r)
        class(native_engine_t), intent(inout) :: self
        type(expr_t),           intent(in)    :: e
        type(resource_limit_t), intent(in), optional :: limit
        type(engine_result_t)                 :: r
        type(expr_t)                          :: factored
        real(dp)                              :: started
        logical                               :: refused, factor_ok
        character(:), allocatable             :: reason, factor_reason
        type(resource_limit_t)                :: active_limit

        started = wall_seconds()
        r%value = e
        call resource_exceeded(e, limit, "factor", refused, reason)
        if (refused) then
            r%message = str(reason)
            r%seconds = wall_seconds() - started
            return
        end if
        if (.not. associated(e%a, self%home)) then
            r%message = str("native: expression belongs to a different arena")
            r%seconds = wall_seconds() - started
            return
        end if

        call prepare_id_cache(self%factor_cache, &
            self%factor_cache_generation, e%a)
        if (self%factor_cache(e%id) /= 0) then
            r%value%id = self%factor_cache(e%id)
            r%ok = .true.
            call set_simplify_condition(e, r%value%id, r)
            r%seconds = wall_seconds() - started
            return
        end if

        call poly_factor(e%a, e, factored, factor_ok, factor_reason, primitive=.true.)
        if (.not. factor_ok) then
            r%message = str(factor_reason)
            r%seconds = wall_seconds() - started
            return
        end if
        if (present(limit)) active_limit = limit
        active_limit%visited_nodes = 0_int64
        active_limit%exceeded_kind = 0
        factored%id = simplify_root_id(e%a, factored%id, active_limit)
        if (active_limit%exceeded_kind /= 0) then
            r%message = str(resource_failure("factor", active_limit))
            r%seconds = wall_seconds() - started
            return
        end if
        r%value = factored
        r%ok = .true.
        call set_simplify_condition(e, factored%id, r)
        self%factor_cache(e%id) = factored%id
        r%seconds = wall_seconds() - started
    end function native_factor

    subroutine set_simplify_condition(original, simplified_id, result)
        type(expr_t),        intent(in)    :: original
        integer,             intent(in)    :: simplified_id
        type(engine_result_t), intent(inout) :: result

        if (simplified_id == original%id) return
        if (.not. has_symbolic_denominator(original%a, original%id)) return
        result%conditional = .true.
        result%condition = str("cancelled denominator bases must be nonzero")
    end subroutine set_simplify_condition

    function native_zero_test(self, e) result(r)
        class(native_engine_t), intent(inout) :: self
        type(expr_t),           intent(in)    :: e
        type(engine_result_t)                 :: r

        r = native_zero_test_core(self, e)
        ! A numerator that cancels to zero over a denominator that is itself
        ! identically zero is 0/0: undecided, never zero.
        if (r%verdict == VERDICT_TRUE) then
            if (has_vanishing_denominator(self, e)) r%verdict = VERDICT_UNKNOWN
        end if
    end function native_zero_test

    function native_zero_test_core(self, e) result(r)
        class(native_engine_t), intent(inout) :: self
        type(expr_t),           intent(in)    :: e
        type(engine_result_t)                 :: r
        type(engine_result_t) :: simplified
        type(engine_result_t) :: expanded
        type(expr_t) :: normalised, exp_input, trig_normalised, together, cancelled
        type(expr_t) :: renormalised
        type(expr_t) :: numerator, denominator
        logical :: saw_exponential, decidable, formal_exponential
        logical :: branch_sensitive
        logical :: trig_ok, together_ok, cancel_ok
        logical :: saw_exponential_again, decidable_again, formal_exponential_again
        logical :: exact_decidable, rational_form_incomplete, radical_zero
        character(:), allocatable :: trig_reason, cancel_reason

        simplified = self%simplify(e)
        r = simplified
        r%verdict = VERDICT_UNKNOWN
        if (.not. simplified%ok) return

        ! The ordinary simplifier already decides exact scalar results. Do not
        ! send the common `... - ... -> 0` identity through the exponential,
        ! rational, and expansion normal forms below; that work is only needed
        ! for a genuinely unresolved symbolic residual.
        call exact_zero_verdict(simplified%value, r%verdict, exact_decidable)
        if (exact_decidable) return

        ! The general simplifier deliberately does not rewrite exponentials:
        ! that would make ordinary pretty-printing choose a complex
        ! exponential spelling.  Zero testing has a different contract, so
        ! use a conservative formal exponential fragment here and then run
        ! the ordinary simplifier over the resulting product.
        exp_input = simplified%value
        call trig_to_exp(exp_input, trig_normalised, trig_ok, trig_reason)
        if (trig_ok) then
            if (trig_normalised%id /= exp_input%id) then
                exp_input = trig_normalised
            end if
        end if
        normalised = native_exp_normal_form(exp_input, &
            saw_exponential, decidable, formal_exponential)
        rational_form_incomplete = .false.
        call poly_together(normalised%a, normalised, together, together_ok, &
            cancel_reason)
        if (together_ok) normalised = together
        if (.not. together_ok) rational_form_incomplete = .true.
        numerator = poly_numerator(normalised%a, normalised)
        denominator = poly_denominator(normalised%a, normalised)
        expanded = self%expand(numerator)
        if (expanded%ok) then
            normalised = expanded%value / denominator
            renormalised = native_exp_normal_form(normalised, &
                saw_exponential_again, decidable_again, &
                formal_exponential_again)
            normalised = renormalised
            saw_exponential = saw_exponential .or. saw_exponential_again
            decidable = decidable .and. decidable_again
            formal_exponential = formal_exponential .and. &
                formal_exponential_again
            call poly_together(normalised%a, normalised, together, together_ok, &
                cancel_reason)
            if (together_ok) normalised = together
            if (.not. together_ok) rational_form_incomplete = .true.
        else
            rational_form_incomplete = .true.
        end if
        call poly_cancel(normalised%a, normalised, cancelled, cancel_ok, &
            cancel_reason)
        if (cancel_ok) normalised = cancelled
        if (.not. cancel_ok) rational_form_incomplete = .true.
        renormalised = native_exp_normal_form(normalised, &
            saw_exponential_again, decidable_again, formal_exponential_again)
        normalised = renormalised
        saw_exponential = saw_exponential .or. saw_exponential_again
        decidable = decidable .and. decidable_again
        formal_exponential = formal_exponential .and. formal_exponential_again
        ! Polynomial folding can expose an ordinary exact zero even when the
        ! input contained no exponential. Re-run the native simplifier for
        ! every normalized result before selecting the verdict.
        r = self%simplify(normalised)
        if (.not. r%ok) return
        branch_sensitive = has_branch_sensitive_power(r%value%a, r%value%id)

        select case (r%value%kind())
        case (NK_INT, NK_RAT)
            if (r%value%int_value() == 0_int64) then
                r%verdict = VERDICT_TRUE
            else
                r%verdict = VERDICT_FALSE
            end if
        case (NK_BIG_INT, NK_BIG_RAT)
            ! Canonical zero is always downcast to NK_INT.
            r%verdict = VERDICT_FALSE
        case (NK_REAL)
            if (r%value%real_value() == 0.0_dp) then
                r%verdict = VERDICT_TRUE
            else
                r%verdict = VERDICT_FALSE
            end if
        case (NK_ALGEBRAIC)
            call algebraic_zero_status(r%value, r%verdict)
        end select
        ! A refused rational normalization is not canonical: arithmetic,
        ! term, degree, variable and other bounds all leave a residual whose
        ! structure cannot establish NONZERO. Exact scalar decisions above
        ! remain valid independently of any earlier refusal.
        if (decidable .and. formal_exponential .and. .not. branch_sensitive .and. &
            .not. rational_form_incomplete .and. r%verdict == VERDICT_UNKNOWN .and. &
            .not. dependent_logarithms(r%value)) then
            ! Distinct canonical formal exponentials are distinct functions.
            ! The same fragment also includes exact rational expressions; an
            ! unsupported head must remain UNKNOWN.
            r%verdict = VERDICT_FALSE
        end if
        ! Defining relations provide additional proofs only after the existing
        ! decision path is exhausted. Prove the original input expression,
        ! independently of the intervening expansion/exponential rewrites.
        ! No previously decided verdict changes.
        if (r%verdict == VERDICT_UNKNOWN .and. branch_sensitive) then
            call poly_radical_zero(e%a, e, radical_zero)
            ! The raw derivative of a radical expression can be UNKNOWN while its
            ! simplified form is provable; the same relations apply to both.
            if (.not. radical_zero .and. simplified%value%id /= e%id) then
                call poly_radical_zero(simplified%value%a, simplified%value, &
                    radical_zero)
            end if
            if (radical_zero) then
                r%verdict = VERDICT_TRUE
                r%value = num(e%a, 0_int64)
            end if
        end if
    end function native_zero_test_core

    !> Does e contain base**(-p), p > 0, with a base that simplifies to 0?
    recursive logical function has_vanishing_denominator(self, e) result(yes)
        class(native_engine_t), intent(inout) :: self
        type(expr_t),           intent(in)    :: e
        type(engine_result_t) :: base
        type(expr_t) :: exponent
        integer :: k

        yes = .false.
        if (e%kind() == NK_POW) then
            exponent = e%arg(2)
            if (exponent%kind() == NK_INT .or. exponent%kind() == NK_RAT) then
                if (exponent%int_value() < 0_int64) then
                    base = self%simplify(e%arg(1))
                    if (base%ok) then
                        if (base%value%kind() == NK_INT) then
                            if (base%value%int_value() == 0_int64) then
                                yes = .true.
                                return
                            end if
                        end if
                    end if
                end if
            end if
        end if
        do k = 1, e%nargs()
            if (has_vanishing_denominator(self, e%arg(k))) then
                yes = .true.
                return
            end if
        end do
    end function has_vanishing_denominator

    function native_diff(self, e, v) result(r)
        class(native_engine_t), intent(inout) :: self
        type(expr_t),           intent(in)    :: e, v
        type(engine_result_t)                 :: r
        type(expr_t) :: raw
        real(dp) :: started
        integer :: slot
        logical :: cacheable

        started = wall_seconds()
        cacheable = .false.
        if (.not. associated(self%assumptions)) then
            if (associated(e%a, self%home)) then
                if (associated(v%a, self%home)) cacheable = .true.
            end if
        end if
        if (cacheable) then
            call prepare_diff_cache(self, e)
            slot = diff_cache_slot(e%id, v%id, size(self%diff_cache_result))
            if (self%diff_cache_expression(slot) == e%id .and. &
                self%diff_cache_variable(slot) == v%id) then
                r%value = e
                r%value%id = self%diff_cache_result(slot)
                r%ok = .true.
                r%seconds = wall_seconds() - started
                return
            end if
        end if
        raw = diff_expr(e, v)
        r = self%simplify(raw)
        if (r%ok .and. cacheable) then
            self%diff_cache_expression(slot) = e%id
            self%diff_cache_variable(slot) = v%id
            self%diff_cache_result(slot) = r%value%id
        end if
        r%seconds = wall_seconds() - started
    end function native_diff

    function native_expand(self, e, limit) result(r)
        class(native_engine_t), intent(inout) :: self
        type(expr_t),           intent(in)    :: e
        type(resource_limit_t), intent(in), optional :: limit
        type(engine_result_t)                 :: r
        type(expr_t) :: expanded, reexpanded
        real(dp) :: started
        logical :: refused
        character(:), allocatable :: reason
        type(resource_limit_t) :: active_limit
        integer :: base_id
        integer(int64) :: exponent, denominator
        logical :: exact, multinomial_ok

        started = wall_seconds()
        r%value = e
        call resource_exceeded(e, limit, "expand", refused, reason)
        if (refused) then
            r%message = str(reason)
            r%seconds = wall_seconds() - started
            return
        end if
        if (present(limit)) active_limit = limit
        active_limit%visited_nodes = 0_int64
        active_limit%exceeded_kind = 0
        if (.not. associated(e%a, self%home)) then
            r%message = str("native: expression belongs to a different arena")
            r%seconds = wall_seconds() - started
            return
        end if

        if (.not. associated(self%assumptions)) then
            call prepare_id_cache(self%expand_cache, &
                self%expand_cache_generation, e%a)
            if (self%expand_cache(e%id) /= 0) then
                r%value%id = self%expand_cache(e%id)
                r%ok = .true.
                r%seconds = wall_seconds() - started
                return
            end if
        end if

        ! The multinomial kernel already simplifies every generated monomial
        ! and collects like terms. Keep its canonical result instead of
        ! sending it through the general simplifier a second time. Contextual
        ! expansion must use the normal path: the fast kernel does not visit
        ! branch-sensitive children such as sqrt(x**2) under assumptions.
        if (.not. associated(self%assumptions)) then
            if (e%kind() == NK_POW) then
                base_id = e%a%arg_of(e%id, 1)
                call exact_value(e%a, e%a%arg_of(e%id, 2), exponent, denominator, &
                    exact)
                if (exact .and. denominator == 1_int64 .and. exponent >= 0_int64 .and. &
                    exponent <= MAX_EXPAND_POWER .and. e%a%kind_of(base_id) == NK_ADD &
                    .and. is_expanded_id(e%a, base_id)) then
                    expanded = e
                    expanded%id = expand_sum_power(e%a, base_id, exponent, &
                        multinomial_ok, active_limit)
                    if (multinomial_ok) then
                        if (active_limit%exceeded_kind /= 0) then
                            r%message = str(resource_failure("expand", active_limit))
                            r%seconds = wall_seconds() - started
                            return
                        end if
                        r%value = expanded
                        r%ok = .true.
                        self%expand_cache(e%id) = r%value%id
                        r%seconds = wall_seconds() - started
                        return
                    end if
                end if
            end if
        end if

        call reset_workspace(self%expand_memo, self%expand_stamp, &
            self%expand_epoch, e%a%size())
        expanded = e
        expanded%id = expand_id(e%a, e%id, self%expand_memo, &
            self%expand_stamp, self%expand_epoch, active_limit)
        if (active_limit%exceeded_kind /= 0) then
            r%message = str(resource_failure("expand", active_limit))
            r%seconds = wall_seconds() - started
            return
        end if
        ! Collection only: expand does not apply sin(u)**2 + cos(u)**2 = 1.
        r = simplify_core(self, expanded, limit)
        if (r%ok) then
            ! Simplification may select a compact factored candidate.  Only
            ! expand that result again when it still contains a distributable
            ! product or positive power.  The common multinomial path already
            ! produces a canonical expanded sum; walking it through a second
            ! expand/simplify pair was pure overhead.
            if (.not. is_expanded_id(e%a, r%value%id)) then
                call reset_workspace(self%expand_memo, self%expand_stamp, &
                    self%expand_epoch, e%a%size())
                reexpanded = r%value
                reexpanded%id = expand_id(e%a, r%value%id, self%expand_memo, &
                    self%expand_stamp, self%expand_epoch, active_limit)
                if (active_limit%exceeded_kind /= 0) then
                    r%ok = .false.
                    r%message = str(resource_failure("expand", active_limit))
                else
                    call reset_workspace(self%simplify_memo, &
                        self%simplify_stamp, self%simplify_epoch, e%a%size())
                    reexpanded%id = simplify_id(e%a, reexpanded%id, &
                        self%simplify_memo, self%simplify_stamp, &
                        self%simplify_epoch, active_limit)
                    if (active_limit%exceeded_kind /= 0) then
                        r%ok = .false.
                        r%message = str(resource_failure("expand", active_limit))
                        r%value = e
                    else
                        r%value = reexpanded
                    end if
                end if
            end if
        end if
        if (r%ok) then
            if (.not. associated(self%assumptions)) then
                self%expand_cache(e%id) = r%value%id
            end if
        end if
        r%seconds = wall_seconds() - started
    end function native_expand

    !> Id-indexed operation caches are valid only for one arena generation.
    !> Arena clear() deliberately reuses node ids, so retaining a cache entry
    !> across that boundary can return a structurally unrelated expression.
    !> Same-generation calls still take one generation comparison and the
    !> existing direct array lookup.
    subroutine prepare_id_cache(cache, generation, a)
        integer, allocatable, intent(inout) :: cache(:)
        integer(int64), intent(inout) :: generation
        type(arena_t), intent(in) :: a

        if (generation /= a%generation_value()) then
            if (allocated(cache)) deallocate (cache)
            generation = a%generation_value()
        end if
        call ensure_cache(cache, a%size())
    end subroutine prepare_id_cache

    subroutine ensure_cache(cache, needed)
        integer, allocatable, intent(inout) :: cache(:)
        integer,              intent(in)    :: needed
        integer, allocatable :: larger(:)
        integer :: capacity

        if (.not. allocated(cache)) then
            allocate (cache(max(256, needed)), source=0)
            return
        end if
        if (size(cache) >= needed) return

        capacity = size(cache)
        do while (capacity < needed)
            capacity = 2*capacity
        end do
        allocate (larger(capacity), source=0)
        larger(1:size(cache)) = cache
        call move_alloc(larger, cache)
    end subroutine ensure_cache

    !> Prepare the small direct-mapped derivative cache for this arena
    !> generation. Expression ids are only meaningful until arena%clear(), so
    !> generation is part of the cache contract rather than an optimization
    !> detail. A collision only costs a recomputation; it can never change a
    !> result because both ids are checked before a hit is accepted.
    subroutine prepare_diff_cache(self, e)
        class(native_engine_t), intent(inout) :: self
        type(expr_t), intent(in) :: e

        if (self%diff_cache_generation == e%a%generation_value()) return
        if (allocated(self%diff_cache_expression)) then
            deallocate (self%diff_cache_expression)
            deallocate (self%diff_cache_variable)
            deallocate (self%diff_cache_result)
        end if
        allocate (self%diff_cache_expression(DIFF_CACHE_SIZE), source=0)
        allocate (self%diff_cache_variable(DIFF_CACHE_SIZE), source=0)
        allocate (self%diff_cache_result(DIFF_CACHE_SIZE), source=0)
        self%diff_cache_generation = e%a%generation_value()
    end subroutine prepare_diff_cache

    integer function diff_cache_slot(expression, variable, capacity) result(slot)
        integer, intent(in) :: expression, variable, capacity
        integer(int64) :: mixed

        mixed = 104729_int64*int(expression, int64) + &
            130363_int64*int(variable, int64)
        slot = 1 + int(modulo(mixed, int(capacity, int64)))
    end function diff_cache_slot

    subroutine reset_workspace(memo, stamp, epoch, needed)
        integer, allocatable, intent(inout) :: memo(:)
        integer, allocatable, intent(inout) :: stamp(:)
        integer(int64), intent(inout) :: epoch
        integer, intent(in) :: needed
        integer, allocatable :: larger_memo(:)
        integer, allocatable :: larger_stamp(:)
        integer :: capacity

        if (.not. allocated(memo)) then
            capacity = max(256, needed)
            allocate (memo(capacity), source=0)
            allocate (stamp(capacity), source=0)
        else if (size(memo) < needed) then
            capacity = size(memo)
            do while (capacity < needed)
                capacity = 2*capacity
            end do
            allocate (larger_memo(capacity), source=0)
            allocate (larger_stamp(capacity), source=0)
            larger_memo(1:size(memo)) = memo
            larger_stamp(1:size(stamp)) = stamp
            call move_alloc(larger_memo, memo)
            call move_alloc(larger_stamp, stamp)
        end if
        if (epoch == huge(epoch)) then
            stamp = 0
            epoch = 1_int64
        else
            epoch = epoch + 1_int64
        end if
    end subroutine reset_workspace

    recursive function is_expanded_id(a, id) result(expanded)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        logical :: expanded
        integer :: k
        integer(int64) :: exponent, denominator
        logical :: exact

        expanded = .true.
        select case (a%kind_of(id))
        case (NK_ADD, NK_MUL, NK_FUNC)
            do k = 1, a%nargs_of(id)
                if (a%kind_of(id) == NK_MUL) then
                    if (a%kind_of(a%arg_of(id, k)) == NK_ADD) then
                        expanded = .false.
                        return
                    end if
                end if
                if (.not. is_expanded_id(a, a%arg_of(id, k))) then
                    expanded = .false.
                    return
                end if
            end do
        case (NK_POW)
            if (.not. is_expanded_id(a, a%arg_of(id, 1))) return
            if (.not. is_expanded_id(a, a%arg_of(id, 2))) return
            call exact_value(a, a%arg_of(id, 2), exponent, denominator, exact)
            if (exact .and. denominator == 1_int64 .and. exponent > 1_int64) then
                if (a%kind_of(a%arg_of(id, 1)) == NK_ADD) expanded = .false.
            end if
        case default
            continue
        end select
    end function is_expanded_id

    function native_series_coeff(self, e, v, point, order, limit) result(r)
        class(native_engine_t), intent(inout) :: self
        type(expr_t),           intent(in)    :: e, v, point
        integer,                intent(in)    :: order
        type(resource_limit_t), intent(in), optional :: limit
        type(engine_result_t)                 :: r
        type(engine_result_t) :: prepared, differentiated
        type(expr_t) :: derivative, at_point, factorial
        real(dp) :: started
        logical :: factorial_ok
        integer :: k, factorial_id
        logical :: refused, composed
        character(:), allocatable :: reason, why
        type(expr_t), allocatable :: coefficients(:)

        started = wall_seconds()
        r%value = e
        call resource_exceeded(e, limit, "series", refused, reason)
        if (refused) then
            r%message = str(reason)
            r%seconds = wall_seconds() - started
            return
        end if
        if (contains_nonfinite(e%a, point%id)) then
            r%message = str("native: Taylor expansion point must be finite")
            r%seconds = wall_seconds() - started
            return
        end if
        if (order < 0) then
            r%message = str("native: series order must be nonnegative")
            r%seconds = wall_seconds() - started
            return
        end if

        ! Composition first; see native_series. It needs no factorial.
        call compose_series(self, e, v, point, order, at_point, composed, &
            why, coefficients)
        if (composed) then
            r%ok = .true.
            r%value = coefficients(order + 1)
            r%seconds = wall_seconds() - started
            return
        end if

        ! Expand and cancel polynomial powers before substituting the center.
        ! This turns removable forms such as (2*a*r + 4*b*r**3)/r into a
        ! regular polynomial before r=0 is applied.
        prepared = self%expand(e, limit)
        if (.not. prepared%ok) then
            r = prepared
            r%seconds = wall_seconds() - started
            return
        end if
        derivative = prepared%value
        do k = 1, order
            differentiated = self%diff(derivative, v)
            if (.not. differentiated%ok) then
                r = differentiated
                r%seconds = wall_seconds() - started
                return
            end if
            derivative = differentiated%value
        end do
        at_point = subs(derivative, v, point)
        factorial = num(e%a, order)
        call exact_factorial_value(e%a, factorial%id, factorial_id, &
            factorial_ok)
        factorial%id = factorial_id
        if (.not. factorial_ok) then
            r%message = str("native: series order exceeds the exact "// &
                "factorial bound")
            r%seconds = wall_seconds() - started
            return
        end if
        r = self%simplify(at_point/factorial, limit)
        if (r%ok) then
            if (contains_nonfinite(e%a, r%value%id) .or. &
                contains_singular_power(e%a, r%value%id) .or. &
                contains_opaque_derivative(e%a, r%value%id)) then
                r%ok = .false.
                r%message = str(series_refusal(e%a, r%value%id))
            end if
        end if

        r%seconds = wall_seconds() - started
    end function native_series_coeff

    function native_series(self, e, v, point, order, limit) result(r)
        class(native_engine_t), intent(inout) :: self
        type(expr_t),           intent(in)    :: e, v, point
        integer,                intent(in)    :: order
        type(resource_limit_t), intent(in), optional :: limit
        type(engine_result_t)                 :: r
        type(engine_result_t) :: coefficient, simplified
        type(expr_t) :: polynomial, term
        integer :: k
        real(dp) :: started
        logical :: refused, composed
        character(:), allocatable :: reason, why

        started = wall_seconds()
        r%value = e
        call resource_exceeded(e, limit, "series", refused, reason)
        if (refused) then
            r%message = str(reason)
            r%seconds = wall_seconds() - started
            return
        end if
        if (order < 0) then
            r%message = str("native: series order must be nonnegative")
            r%seconds = wall_seconds() - started
            return
        end if

        ! Composition handles removable forms such as (u - asinh(u))/u**3,
        ! where every derivative is a 0/0 form at the point and substitution
        ! can silently cancel a singular factor. The derivative route remains
        ! for heads composition refuses.
        call compose_series(self, e, v, point, order, polynomial, composed, why)
        if (composed) then
            r%ok = .true.
            r%value = polynomial
            r%seconds = wall_seconds() - started
            return
        end if
        polynomial = point - point
        do k = 0, order
            coefficient = self%series_coeff(e, v, point, k, limit)
            if (.not. coefficient%ok) then
                r = coefficient
                r%seconds = wall_seconds() - started
                return
            end if
            term = coefficient%value*(v - point)**k
            polynomial = polynomial + term
        end do
        simplified = self%simplify(polynomial, limit)
        r = simplified
        r%seconds = wall_seconds() - started
    end function native_series

    !> Laurent series for an expression with a structurally recognised integer
    !> pole at `point`. The pole is removed first, then the ordinary Taylor
    !> coefficient path is used on the regularised expression. This keeps the
    !> two series implementations on one coefficient oracle and refuses
    !> singular structures whose order cannot be established exactly.
    function native_laurent_series(self, e, v, point, lowest, highest, limit) &
            result(r)
        class(native_engine_t), intent(inout) :: self
        type(expr_t),           intent(in)    :: e, v, point
        integer,                intent(in)    :: lowest, highest
        type(resource_limit_t), intent(in), optional :: limit
        type(engine_result_t)                 :: r
        type(engine_result_t) :: shifted_result, regular_result, coefficient
        type(expr_t) :: shifted, regular, series, term
        integer :: pole, first, last, k
        logical :: found, refused
        real(dp) :: started
        character(:), allocatable :: reason

        started = wall_seconds()
        r%value = e
        call resource_exceeded(e, limit, "laurent series", refused, reason)
        if (refused) then
            r%message = str(reason)
            r%seconds = wall_seconds() - started
            return
        end if
        if (lowest > highest) then
            r%message = str("native: Laurent series bounds are reversed")
            r%seconds = wall_seconds() - started
            return
        end if
        if (lowest >= 0) then
            r = self%series(e, v, point, highest, limit)
            r%seconds = wall_seconds() - started
            return
        end if

        shifted_result = self%simplify(v - point, limit)
        if (shifted_result%ok) then
            shifted = shifted_result%value
        else
            shifted = v - point
        end if
        pole = 0
        found = .false.
        call pole_order(e, shifted, pole, found)
        if (.not. found .or. pole <= 0) then
            r%message = str("native: Laurent series needs a recognised "// &
                "integer power of the shifted variable")
            r%seconds = wall_seconds() - started
            return
        end if

        first = max(0, lowest + pole)
        last = highest + pole
        if (last < first .or. last > 64) then
            r%message = str("native: Laurent series order exceeds the "// &
                "bounded regular-series limit")
            r%seconds = wall_seconds() - started
            return
        end if

        regular_result = self%simplify(e*shifted**num(e%a, pole), limit)
        if (.not. regular_result%ok) then
            r = regular_result
            r%seconds = wall_seconds() - started
            return
        end if
        regular = regular_result%value
        series = num(e%a, 0)
        do k = first, last
            coefficient = self%series_coeff(regular, v, point, k, limit)
            if (.not. coefficient%ok) then
                r = coefficient
                r%seconds = wall_seconds() - started
                return
            end if
            term = coefficient%value*shifted**num(e%a, k - pole)
            series = series + term
        end do
        r = self%simplify(series, limit)
        r%seconds = wall_seconds() - started
    end function native_laurent_series

    recursive subroutine pole_order(e, shifted, order, found)
        type(expr_t), intent(in)    :: e, shifted
        integer,      intent(inout) :: order
        logical,      intent(inout) :: found
        type(expr_t) :: exponent_node, base
        integer(int64) :: exponent, denominator
        logical :: exact
        integer :: k, child_order
        logical :: child_found

        select case (e%kind())
        case (NK_ADD)
            do k = 1, e%nargs()
                child_order = 0
                child_found = .false.
                call pole_order(e%arg(k), shifted, child_order, child_found)
                if (child_found) then
                    order = max(order, child_order)
                    found = .true.
                end if
            end do
        case (NK_MUL)
            do k = 1, e%nargs()
                child_order = 0
                child_found = .false.
                call pole_order(e%arg(k), shifted, child_order, child_found)
                if (child_found) then
                    order = order + child_order
                    found = .true.
                end if
            end do
        case (NK_POW)
            base = e%arg(1)
            exponent_node = e%arg(2)
            if (.not. (base == shifted)) return
            call exact_value(e%a, exponent_node%id, exponent, denominator, exact)
            if (.not. exact .or. denominator /= 1_int64) return
            if (exponent >= 0_int64 .or. exponent == MIN_I64) return
            if (exponent < -64_int64) return
            order = order + int(-exponent)
            found = .true.
        end select
    end subroutine pole_order

    function native_solve(self, e, v, limit) result(r)
        class(native_engine_t), intent(inout) :: self
        type(expr_t),           intent(in)    :: e, v
        type(resource_limit_t), intent(in), optional :: limit
        type(engine_result_t)                 :: r
        type(engine_result_t) :: coefficient, constant, linearity, candidate
        type(engine_result_t) :: verified
        type(expr_t) :: derivative, residual
        real(dp) :: started
        logical :: conditional
        logical :: refused
        character(:), allocatable :: reason

        started = wall_seconds()
        r%value = e
        conditional = .false.
        call resource_exceeded(e, limit, "solve", refused, reason)
        if (refused) then
            r%message = str(reason)
            r%seconds = wall_seconds() - started
            return
        end if

        derivative = diff_expr(e, v)
        coefficient = self%simplify(derivative, limit)
        if (.not. coefficient%ok) then
            r = coefficient
            r%seconds = wall_seconds() - started
            return
        end if

        linearity = self%zero_test(diff_expr(coefficient%value, v))
        if (linearity%verdict /= VERDICT_TRUE) then
            r%message = str("native: equation is not linear in the variable")
            r%seconds = wall_seconds() - started
            return
        end if

        verified = self%zero_test(coefficient%value)
        if (verified%verdict == VERDICT_TRUE) then
            r%message = str("native: linear coefficient is zero")
            r%seconds = wall_seconds() - started
            return
        end if
        if (verified%verdict == VERDICT_UNKNOWN .or. &
            (verified%verdict == VERDICT_FALSE .and. &
            .not. definitely_nonzero(e%a, coefficient%value%id))) then
            conditional = .true.
        end if

        constant = self%simplify(subs(e, v, v - v), limit)
        if (.not. constant%ok) then
            r = constant
            r%seconds = wall_seconds() - started
            return
        end if
        candidate = self%simplify(-constant%value/coefficient%value, limit)
        if (.not. candidate%ok) then
            r = candidate
            r%seconds = wall_seconds() - started
            return
        end if

        residual = subs(e, v, candidate%value)
        verified = self%zero_test(residual)
        if (verified%verdict /= VERDICT_TRUE) then
            r%message = str("native: candidate could not be verified")
            r%seconds = wall_seconds() - started
            return
        end if

        r = candidate
        r%ok = .true.
        if (conditional) then
            r%conditional = .true.
            r%condition = str("linear coefficient must be nonzero")
        end if
        r%seconds = wall_seconds() - started
    end function native_solve

    subroutine factorial_i64(order, value, ok)
        integer,        intent(in)  :: order
        integer(int64), intent(out) :: value
        logical,        intent(out) :: ok
        integer(int64) :: next
        integer :: k

        value = 1_int64
        ok = .true.
        do k = 2, order
            call checked_mul(value, int(k, int64), next, ok)
            if (.not. ok) return
            value = next
        end do
    end subroutine factorial_i64

    !> Gamma(order/2) for odd order: sqrt(pi) times the exact rational
    !> (2m)!/(4**m m!) at m + 1/2, and (-4)**k k!/(2k)! at 1/2 - k. Left
    !> unevaluated when the rational would leave int64.
    !> Bernoulli numbers B_0 .. B_m (B_1 = -1/2) as exact arena numbers from
    !> sum_(j=0)^(n) binomial(n+1, j) B_j = 0. The odd ones past B_1 vanish.
    recursive subroutine bernoulli_ids(a, m, b)
        type(arena_t), intent(inout) :: a
        integer(int64), intent(in)   :: m
        integer, intent(out)         :: b(0:m)
        integer(int64) :: n, j, bin, g
        integer :: acc
        b(0) = a%int(1_int64)
        do n = 1_int64, m
            if (n > 1_int64 .and. mod(n, 2_int64) == 1_int64) then
                b(n) = a%int(0_int64)
                cycle
            end if
            acc = a%int(0_int64)
            bin = 1_int64
            do j = 0_int64, n - 1_int64
                if (j > 0_int64) then
                    ! binomial(n+1, j) = binomial(n+1, j-1) (n+2-j)/j, divided first.
                    g = gcd_i64(bin, j)
                    bin = (bin/g)*((n + 2_int64 - j)/(j/g))
                end if
                if (j > 1_int64 .and. mod(j, 2_int64) == 1_int64) cycle
                acc = simplify_add(a, [acc, simplify_mul(a, [a%int(bin), b(j)])])
            end do
            b(n) = simplify_mul(a, [a%rat(-1_int64, n + 1_int64), acc])
        end do
    end subroutine bernoulli_ids

    !> zeta(n) for integer n, DLMF 25.6.1-25.6.3: zeta(0) = -1/2, zeta(1) = zoo,
    !> zeta(2m) = (-1)**(m+1) B_2m (2 pi)**(2m)/(2 (2m)!), zeta(-n) = -B_(n+1)/(n+1)
    !> for n >= 1. Odd n >= 3 stay unevaluated, as do orders past 60, where
    !> the int64 binomials of the Bernoulli recurrence would overflow.
    recursive subroutine exact_zeta_value(a, s, out, ok)
        type(arena_t), intent(inout) :: a
        integer, intent(in)          :: s
        integer, intent(out)         :: out
        logical, intent(out)         :: ok
        integer(int64) :: n, den, k
        integer, allocatable :: b(:), factors(:)
        logical :: exact
        out = 0
        ok = .false.
        call exact_value(a, s, n, den, exact)
        if (.not. exact .or. den /= 1_int64 .or. abs(n) > 60_int64) return
        ok = .true.
        if (n == 0_int64) then
            out = a%rat(-1_int64, 2_int64)
        else if (n == 1_int64) then
            out = a%const("zoo")
        else if (n < 0_int64 .and. mod(n, 2_int64) == 0_int64) then
            out = a%int(0_int64)
        else if (n < 0_int64) then
            allocate (b(0:1_int64 - n))
            call bernoulli_ids(a, 1_int64 - n, b)
            out = simplify_mul(a, [a%rat(-1_int64, 1_int64 - n), b(1_int64 - n)])
        else if (mod(n, 2_int64) == 0_int64) then
            allocate (b(0:n), factors(n + 3_int64))
            call bernoulli_ids(a, n, b)
            ! (2 pi)**n/(2 n!) = (1/2) prod_(k=1..n) (2/k) pi**n
            do k = 1_int64, n
                factors(k) = a%rat(2_int64, k)
            end do
            factors(n + 1_int64) = a%rat(merge(1_int64, -1_int64, mod(n/2_int64, 2_int64) == 1_int64), &
                2_int64)
            factors(n + 2_int64) = b(n)
            factors(n + 3_int64) = a%pow(a%const("pi"), a%int(n))
            out = simplify_mul(a, factors)
        else
            ok = .false.
        end if
    end subroutine exact_zeta_value

    !> Closed forms of Li_s(z) (DLMF 25.12): Li_s(0) = 0, Li_s(1) = zeta(s),
    !> Li_s(-1) = (2**(1-s) - 1) zeta(s) and -log(2) at s = 1, Li_1(z) = -log(1-z),
    !> Li_(-n)(z) = z A_n(z)/(1-z)**(n+1) with the Eulerian polynomial A_n
    !> (A_0 = 1), and Li_2(1/2) = pi**2/12 - log(2)**2/2.
    recursive subroutine exact_polylog_value(a, args, out, ok)
        type(arena_t), intent(inout) :: a
        integer, intent(in)          :: args(2)
        integer, intent(out)         :: out
        logical, intent(out)         :: ok
        integer(int64) :: n, den, zn, zd, k, j
        integer(int64), allocatable :: eulerian(:), next(:)
        integer, allocatable :: terms(:)
        integer :: z, one_minus_z, arg1(1), log2
        logical :: exact, z_exact
        out = 0
        ok = .false.
        z = args(2)
        if (is_zero_id(a, z)) then
            out = a%int(0_int64)
            ok = .true.
            return
        end if
        call exact_value(a, z, zn, zd, z_exact)
        if (z_exact .and. zn == 1_int64 .and. zd == 1_int64) then
            arg1(1) = args(1)
            out = simplify_function(a, "zeta", arg1)
            ok = .true.
            return
        end if
        call exact_value(a, args(1), n, den, exact)
        if (.not. exact .or. den /= 1_int64) return
        arg1(1) = a%int(2_int64)
        if (z_exact .and. zn == -1_int64 .and. zd == 1_int64) then
            log2 = simplify_function(a, "log", arg1)
            if (n == 1_int64) then
                out = simplify_mul(a, [a%int(-1_int64), log2])
            else
                arg1(1) = args(1)
                out = simplify_mul(a, [simplify_add(a, [simplify_power(a, a%int(2_int64), &
                    a%int(1_int64 - n)), a%int(-1_int64)]), simplify_function(a, "zeta", arg1)])
            end if
            ok = .true.
        else if (z_exact .and. n == 2_int64 .and. zn == 1_int64 .and. zd == 2_int64) then
            log2 = simplify_function(a, "log", arg1)
            out = simplify_add(a, [simplify_mul(a, [a%rat(1_int64, 12_int64), &
                a%pow(a%const("pi"), a%int(2_int64))]), simplify_mul(a, &
                [a%rat(-1_int64, 2_int64), simplify_power(a, log2, a%int(2_int64))])])
            ok = .true.
        else if (n == 1_int64) then
            arg1(1) = simplify_add(a, [a%int(1_int64), simplify_mul(a, [a%int(-1_int64), z])])
            out = simplify_mul(a, [a%int(-1_int64), simplify_function(a, "log", arg1)])
            ok = .true.
        else if (n <= 0_int64 .and. n >= -20_int64) then
            ! A(m, k) = (k+1) A(m-1, k) + (m-k) A(m-1, k-1), A(0, 0) = 1.
            allocate (eulerian(0:-n), next(0:-n), terms(0:-n))
            eulerian = 0_int64
            eulerian(0) = 1_int64
            do j = 1_int64, -n
                next = 0_int64
                do k = 0_int64, j - 1_int64
                    next(k) = (k + 1_int64)*eulerian(k)
                    if (k > 0_int64) next(k) = next(k) + (j - k)*eulerian(k - 1_int64)
                end do
                eulerian = next
            end do
            do k = 0_int64, max(-n - 1_int64, 0_int64)
                terms(k) = simplify_mul(a, [a%int(eulerian(k)), &
                    simplify_power(a, z, a%int(k + 1_int64))])
            end do
            one_minus_z = simplify_add(a, [a%int(1_int64), simplify_mul(a, [a%int(-1_int64), z])])
            out = simplify_mul(a, [simplify_add(a, terms(0:max(-n - 1_int64, 0_int64))), &
                simplify_power(a, one_minus_z, a%int(n - 1_int64))])
            ok = .true.
        end if
    end subroutine exact_polylog_value

    subroutine half_integer_gamma(a, order, out)
        type(arena_t), intent(inout) :: a
        integer(int64), intent(in)   :: order
        integer,        intent(inout) :: out
        integer(int64) :: m, k, numer, denom
        integer :: one_arg(1), factors(2)

        m = (order - 1_int64)/2_int64
        if (abs(m) > 10_int64) return
        numer = 1_int64
        denom = 1_int64
        if (m >= 0_int64) then
            ! (2m)!/(4**m m!) = prod_{k=1..m} (2k - 1)/2
            do k = 1_int64, m
                numer = numer*(2_int64*k - 1_int64)
                denom = denom*2_int64
            end do
        else
            ! Gamma(1/2 - j) = (-2)**j / prod_{k=1..j} (2k - 1)
            do k = 1_int64, -m
                numer = -2_int64*numer
                denom = denom*(2_int64*k - 1_int64)
            end do
        end if
        one_arg(1) = a%const("pi")
        factors(2) = a%func("sqrt", one_arg)
        if (numer == denom) then
            out = factors(2)
        else
            factors(1) = a%rat(numer, denom)
            out = a%mul(factors)
        end if
    end subroutine half_integer_gamma

    subroutine exact_factorial_value(a, id, out, ok)
        type(arena_t), intent(inout) :: a
        integer,        intent(in)    :: id
        integer,        intent(out)   :: out
        logical,        intent(out)   :: ok
        integer(int64) :: order, denominator, factorial_value
        integer        :: k, factor, one_arg(1)
        logical        :: exact, product_ok

        one_arg(1) = id
        out = a%func("factorial", one_arg)
        ok = .false.
        call exact_value(a, id, order, denominator, exact)
        if (.not. exact) return
        if (denominator /= 1_int64) return
        if (order < 0_int64) return
        if (order > MAX_EXACT_FACTORIAL_ORDER) return

        if (order <= 20_int64) then
            call factorial_i64(int(order), factorial_value, product_ok)
            if (product_ok) out = a%int(factorial_value)
            ok = product_ok
            return
        end if

        out = a%int(1_int64)
        do k = 2, int(order)
            factor = a%int(int(k, int64))
            out = exact_mul_node(a, out, factor, product_ok)
            if (.not. product_ok) then
                out = a%func("factorial", one_arg)
                return
            end if
        end do
        ok = .true.
    end subroutine exact_factorial_value

    recursive function simplify_id(a, id, memo, stamp, epoch, limit) result(out)
        type(arena_t), target, intent(inout) :: a
        integer,       intent(in)    :: id
        integer,       intent(inout) :: memo(:)
        integer,       intent(inout) :: stamp(:)
        integer(int64), intent(in) :: epoch
        type(resource_limit_t), intent(inout), optional :: limit
        integer                      :: out
        integer, allocatable :: children(:)
        integer :: k, child, nargs
        integer :: pair(2), unary(1)
        logical :: refused
        character(:), allocatable :: reason

        if (present(limit)) then
            call resource_visit(limit, "simplify", refused, reason)
            if (refused) then
                out = id
                return
            end if
        end if

        if (stamp(id) == epoch) then
            out = memo(id)
            return
        end if

        select case (a%kind_of(id))
        case (NK_ADD, NK_MUL)
            nargs = a%nargs_of(id)
            if (nargs == 2) then
                pair(1) = simplify_id(a, a%arg_of(id, 1), memo, stamp, epoch, limit)
                pair(2) = simplify_id(a, a%arg_of(id, 2), memo, stamp, epoch, limit)
                if (a%kind_of(id) == NK_ADD) then
                    out = simplify_add(a, pair)
                else
                    out = simplify_mul(a, pair)
                end if
            else
                allocate (children(nargs))
                do k = 1, nargs
                    children(k) = simplify_id(a, a%arg_of(id, k), memo, stamp, &
                        epoch, limit)
                end do
                if (a%kind_of(id) == NK_ADD) then
                    out = simplify_add(a, children)
                else
                    out = simplify_mul(a, children)
                end if
            end if
        case (NK_FUNC)
            nargs = a%nargs_of(id)
            if (nargs == 1) then
                child = simplify_id(a, a%arg_of(id, 1), memo, stamp, epoch, limit)
                unary(1) = child
                out = simplify_function(a, chars(a%name_of(id)), unary)
            else if (nargs == 2) then
                pair(1) = simplify_id(a, a%arg_of(id, 1), memo, stamp, epoch, limit)
                pair(2) = simplify_id(a, a%arg_of(id, 2), memo, stamp, epoch, limit)
                out = simplify_function(a, chars(a%name_of(id)), pair)
            else
                allocate (children(nargs))
                do k = 1, nargs
                    children(k) = simplify_id(a, a%arg_of(id, k), memo, stamp, &
                        epoch, limit)
                end do
                out = simplify_function(a, chars(a%name_of(id)), children)
            end if
        case (NK_POW)
            pair(1) = simplify_id(a, a%arg_of(id, 1), memo, stamp, epoch, limit)
            pair(2) = simplify_id(a, a%arg_of(id, 2), memo, stamp, epoch, limit)
            out = simplify_power(a, pair(1), pair(2))
        case default
            out = id
        end select

        stamp(id) = epoch
        memo(id) = out
    end function simplify_id

    subroutine try_contextual_composition(a, id, context, out, applied)
        type(arena_t), target, intent(inout) :: a
        integer, intent(in) :: id
        type(assumption_context_t), intent(in) :: context
        integer, intent(out) :: out
        logical, intent(out) :: applied
        integer :: child_id
        character(:), allocatable :: name

        out = id
        applied = .false.
        if (a%kind_of(id) /= NK_FUNC) return
        if (a%nargs_of(id) /= 1) return
        child_id = a%arg_of(id, 1)
        name = chars(a%name_of(id))
        call try_log_exp_composition(a, name, child_id, context, out, applied)
    end subroutine try_contextual_composition

    subroutine try_log_exp_composition(a, name, child_id, context, out, applied)
        type(arena_t), target, intent(inout) :: a
        character(*), intent(in) :: name
        integer, intent(in) :: child_id
        type(assumption_context_t), intent(in) :: context
        integer, intent(inout) :: out
        logical, intent(out) :: applied
        type(expr_t) :: base_expression
        integer :: composition_base
        integer :: required_fact
        character(:), allocatable :: expected_inner
        character(:), allocatable :: inner_name

        applied = .false.
        select case (name)
        case ("log")
            expected_inner = "exp"
            required_fact = FACT_REAL
        case ("exp")
            expected_inner = "log"
            required_fact = FACT_NONZERO
        case default
            return
        end select
        if (a%kind_of(child_id) /= NK_FUNC) return
        if (a%nargs_of(child_id) /= 1) return
        inner_name = chars(a%name_of(child_id))
        if (inner_name /= expected_inner) return
        composition_base = a%arg_of(child_id, 1)
        base_expression%a => a
        base_expression%id = composition_base
        base_expression%generation = a%generation_value()
        if (.not. implied_fact(context, base_expression, required_fact)) return
        out = composition_base
        applied = .true.
    end subroutine try_log_exp_composition

    recursive subroutine try_algebraic_value(a, out, ok)
        type(arena_t), target, intent(inout) :: a
        integer, intent(inout) :: out
        logical, intent(out) :: ok
        type(str_t) :: value
        type(expr_t) :: expression

        ok = .false.
        if (a%kind_of(out) /= NK_ADD .and. a%kind_of(out) /= NK_MUL .and. &
            a%kind_of(out) /= NK_POW) return
        if (.not. contains_algebraic_atom(a, out)) return
        if (is_gaussian_rational_expression(a, out)) return
        value = algebraic_value(a, out, ok)
        if (.not. ok) return
        expression = algebraic_expr(a, chars(value), ok)
        if (ok) out = expression%id
    end subroutine try_algebraic_value

    function contains_algebraic_atom(a, id) result(found)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        logical :: found
        logical, allocatable :: visited(:)
        allocate(visited(a%size()), source=.false.)
        found = visit_algebraic_atom(a, id, visited)
    end function contains_algebraic_atom

    recursive function visit_algebraic_atom(a, id, visited) result(found)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        logical, intent(inout) :: visited(:)
        logical :: found
        integer :: k

        found = .false.
        if (visited(id)) return
        visited(id) = .true.
        ! A positive result immediately ends the entire search. Revisited
        ! nodes have therefore already been searched with a negative result.
        select case (a%kind_of(id))
        case (NK_ALGEBRAIC)
            found = .true.
        case (NK_CONST)
            found = chars(a%name_of(id)) == "i"
        case (NK_ADD, NK_MUL)
            do k = 1, a%nargs_of(id)
                if (visit_algebraic_atom(a, a%arg_of(id, k), visited)) then
                    found = .true.
                    return
                end if
            end do
        case (NK_POW)
            found = visit_algebraic_atom(a, a%arg_of(id, 1), visited)
        end select
    end function visit_algebraic_atom

    recursive function is_gaussian_rational_expression(a, id) result(found)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        logical :: found
        integer :: k

        found = .false.
        select case (a%kind_of(id))
        case (NK_INT, NK_RAT, NK_BIG_INT, NK_BIG_RAT)
            found = .true.
        case (NK_CONST)
            found = chars(a%name_of(id)) == "i"
        case (NK_ADD, NK_MUL)
            found = a%nargs_of(id) > 0
            do k = 1, a%nargs_of(id)
                if (.not. is_gaussian_rational_expression( &
                    a, a%arg_of(id, k))) then
                    found = .false.
                    return
                end if
            end do
        end select
    end function is_gaussian_rational_expression

    recursive function algebraic_value(a, id, ok) result(value)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        logical, intent(out) :: ok
        type(str_t) :: value
        type(str_t) :: left, right
        integer(int64) :: exponent
        integer :: k

        ok = .true.
        select case (a%kind_of(id))
        case (NK_ALGEBRAIC)
            value = a%algebraic_text_of(id)
        case (NK_CONST)
            if (chars(a%name_of(id)) == "i") then
                value = algebraic_i(ok)
            else
                ok = .false.
            end if
        case (NK_INT, NK_RAT, NK_BIG_INT, NK_BIG_RAT)
            value = algebraic_from_real_text(chars(a%exact_text_of(id)), ok)
        case (NK_ADD, NK_MUL)
            value = str("")
            do k = 1, a%nargs_of(id)
                right = algebraic_value(a, a%arg_of(id, k), ok)
                if (.not. ok) return
                if (k == 1) then
                    value = right
                else
                    left = value
                    if (a%kind_of(id) == NK_ADD) then
                        value = algebraic_add(chars(left), chars(right), ok)
                    else
                        value = algebraic_mul(chars(left), chars(right), ok)
                    end if
                    if (.not. ok) return
                end if
            end do
        case (NK_POW)
            if (a%kind_of(a%arg_of(id, 2)) /= NK_INT) then
                ok = .false.
                return
            end if
            exponent = a%num_of(a%arg_of(id, 2))
            left = algebraic_value(a, a%arg_of(id, 1), ok)
            if (.not. ok) return
            value = algebraic_pow(chars(left), exponent, ok)
        case default
            ok = .false.
        end select
    end function algebraic_value

    function algebraic_from_real_text(text, ok) result(value)
        character(*), intent(in) :: text
        logical, intent(out) :: ok
        type(str_t) :: value

        value = algebraic_from_re_im(text, "0", ok)
    end function algebraic_from_real_text

    subroutine algebraic_zero_status(e, verdict)
        type(expr_t), intent(in) :: e
        integer, intent(out) :: verdict
        integer :: real_sign, imag_sign
        logical :: ok

        call algebraic_signs(chars(e%algebraic_text()), real_sign, imag_sign, ok)
        if (.not. ok) then
            verdict = VERDICT_UNKNOWN
        else if (real_sign == 0 .and. imag_sign == 0) then
            verdict = VERDICT_TRUE
        else
            verdict = VERDICT_FALSE
        end if
    end subroutine algebraic_zero_status

    subroutine exact_zero_verdict(e, verdict, decided)
        type(expr_t), intent(in) :: e
        integer, intent(out) :: verdict
        logical, intent(out) :: decided

        verdict = VERDICT_UNKNOWN
        decided = .true.
        select case (e%kind())
        case (NK_INT, NK_RAT)
            if (e%int_value() == 0_int64) then
                verdict = VERDICT_TRUE
            else
                verdict = VERDICT_FALSE
            end if
        case (NK_BIG_INT, NK_BIG_RAT)
            ! Canonical zero is downcast to NK_INT by the arena.
            verdict = VERDICT_FALSE
        case (NK_REAL)
            if (e%real_value() == 0.0_dp) then
                verdict = VERDICT_TRUE
            else
                verdict = VERDICT_FALSE
            end if
        case (NK_ALGEBRAIC)
            call algebraic_zero_status(e, verdict)
            decided = verdict /= VERDICT_UNKNOWN
        case default
            decided = .false.
        end select
    end subroutine exact_zero_verdict

    function native_exp_normal_form(e, saw_exponential, decidable, &
            formal_exponential) result(out)
        type(expr_t), intent(in) :: e
        logical, intent(out)      :: saw_exponential, decidable
        logical, intent(out)      :: formal_exponential
        type(expr_t)              :: out
        integer, allocatable      :: memo(:)
        logical, allocatable      :: done(:)

        saw_exponential = .false.
        decidable = .true.
        formal_exponential = .true.
        allocate (memo(e%a%size()), source=0)
        allocate (done(e%a%size()), source=.false.)
        out = e
        out%id = normalise_exp_id(e%a, e%id, memo, done, &
            saw_exponential, decidable, formal_exponential)
    end function native_exp_normal_form

    recursive function normalise_exp_id(a, id, memo, done, saw_exponential, &
            decidable, formal_exponential) result(out)
        type(arena_t), target, intent(inout) :: a
        integer, intent(in)                  :: id
        integer, intent(inout)                :: memo(:)
        logical, intent(inout)                :: done(:)
        logical, intent(inout)                :: saw_exponential, decidable
        logical, intent(inout)                :: formal_exponential
        integer                                :: out, k, child, base, exponent
        integer(int64)                         :: power, denominator
        logical                                :: exact
        character(:), allocatable              :: name
        integer :: one(1)
        integer(int64) :: pi_multiple, pi_denominator
        integer :: periodic_value
        logical :: pi_multiple_ok, periodic_ok

        if (done(id)) then
            out = memo(id)
            return
        end if

        select case (a%kind_of(id))
        case (NK_ADD)
            out = a%int(0_int64)
            do k = 1, a%nargs_of(id)
                child = normalise_exp_id(a, a%arg_of(id, k), memo, done, &
                    saw_exponential, decidable, formal_exponential)
                out = add_pair(a, out, child)
            end do
        case (NK_MUL)
            out = normalise_exp_product(a, id, memo, done, saw_exponential, &
                decidable, formal_exponential)
        case (NK_POW)
            base = normalise_exp_id(a, a%arg_of(id, 1), memo, done, &
                saw_exponential, decidable, formal_exponential)
            exponent = normalise_exp_id(a, a%arg_of(id, 2), memo, done, &
                saw_exponential, decidable, formal_exponential)
            if (is_exp_node(a, base)) then
                call exact_value(a, exponent, power, denominator, exact)
                if (exact .and. denominator == 1_int64) then
                    saw_exponential = .true.
                    if (power == 0_int64) then
                        out = a%int(1_int64)
                    else
                        child = mul_pair(a, a%arg_of(base, 1), &
                            a%int(power))
                        out = normalise_exp_argument(a, child)
                    end if
                else
                    out = simplify_power(a, base, exponent)
                end if
            else
                out = simplify_power(a, base, exponent)
            end if
        case (NK_FUNC)
            name = chars(a%name_of(id))
            if (name == "exp") then
                saw_exponential = .true.
                if (a%nargs_of(id) /= 1) then
                    decidable = .false.
                    out = id
                else
                    child = normalise_exp_id(a, a%arg_of(id, 1), memo, done, &
                        saw_exponential, decidable, formal_exponential)
                    if (.not. formal_exp_argument(a, child)) &
                        formal_exponential = .false.
                    call rational_i_pi_multiple(a, child, pi_multiple, &
                        pi_denominator, pi_multiple_ok)
                    periodic_ok = .false.
                    if (pi_multiple_ok) then
                        periodic_value = exact_periodic_constant(a, pi_multiple, &
                            pi_denominator, periodic_ok)
                    end if
                    if (periodic_ok) then
                        out = periodic_value
                    else
                        out = normalise_exp_argument(a, child)
                    end if
                end if
            else if (name == "log") then
                if (a%nargs_of(id) /= 1) then
                    decidable = .false.
                    out = id
                else
                    child = normalise_exp_id(a, a%arg_of(id, 1), memo, done, &
                        saw_exponential, decidable, formal_exponential)
                    one(1) = child
                    out = a%func(name, one)
                end if
            else if (name == "sqrt") then
                if (a%nargs_of(id) /= 1) then
                    decidable = .false.
                    out = id
                else
                    child = normalise_exp_id(a, a%arg_of(id, 1), memo, done, &
                        saw_exponential, decidable, formal_exponential)
                    out = simplify_power(a, child, &
                        a%rat(1_int64, 2_int64))
                end if
            else
                ! This normal form is deliberately narrower than the general
                ! native simplifier. Returning UNKNOWN for an unrecognised
                ! function is safer than treating it as an algebraic atom and
                ! claiming that its residual is nonzero.
                decidable = .false.
                out = id
            end if
        case default
            out = id
        end select

        done(id) = .true.
        memo(id) = out
    end function normalise_exp_id

    recursive function normalise_exp_product(a, id, memo, done, saw_exponential, &
            decidable, formal_exponential) result(out)
        type(arena_t), target, intent(inout) :: a
        integer, intent(in)                  :: id
        integer, intent(inout)                :: memo(:)
        logical, intent(inout)                :: done(:)
        logical, intent(inout)                :: saw_exponential, decidable
        logical, intent(inout)                :: formal_exponential
        integer                                :: out, k, child, exponent
        integer                                :: other, exp_sum, exp_factor
        logical                                :: have_exponential

        other = a%int(1_int64)
        have_exponential = .false.
        do k = 1, a%nargs_of(id)
            child = normalise_exp_id(a, a%arg_of(id, k), memo, done, &
                saw_exponential, decidable, formal_exponential)
            if (is_exp_node(a, child)) then
                exponent = a%arg_of(child, 1)
                if (have_exponential) then
                    exp_sum = add_pair(a, exp_sum, exponent)
                else
                    exp_sum = exponent
                    have_exponential = .true.
                end if
            else
                other = mul_pair(a, other, child)
            end if
        end do

        if (have_exponential) then
            exp_factor = normalise_exp_argument(a, exp_sum)
            out = mul_pair(a, other, exp_factor)
        else
            out = other
        end if
    end function normalise_exp_product

    function normalise_exp_argument(a, argument) result(out)
        type(arena_t), intent(inout) :: a
        integer, intent(in)           :: argument
        integer                       :: out, k, factor

        out = a%int(1_int64)
        if (a%kind_of(argument) == NK_ADD) then
            do k = 1, a%nargs_of(argument)
                factor = make_exp(a, a%arg_of(argument, k))
                out = mul_pair(a, out, factor)
            end do
        else
            out = make_exp(a, argument)
        end if
    end function normalise_exp_argument

    function make_exp(a, argument) result(out)
        type(arena_t), intent(inout) :: a
        integer, intent(in)           :: argument
        integer                       :: out
        integer                       :: one(1)
        logical :: log_power_ok

        call exp_log_power(a, argument, out, log_power_ok)
        if (log_power_ok) return
        one(1) = argument
        out = simplify_function(a, "exp", one)
    end function make_exp

    !> Rewrite exp(c*log(x)) to x**c for an exact rational c. The operation is
    !> used only by the exponential zero-test normal form; symbolic cofactors
    !> stay untouched and therefore remain UNKNOWN there.
    subroutine exp_log_power(a, argument, out, ok)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)     :: argument
        integer,       intent(out)   :: out
        logical,       intent(out)   :: ok
        integer :: k, factor, log_id
        integer(int64) :: coefficient_numerator, coefficient_denominator
        integer(int64) :: numerator, denominator
        integer(int64) :: product_numerator, product_denominator
        logical :: exact, product_ok

        out = argument
        ok = .false.
        log_id = 0
        coefficient_numerator = 1_int64
        coefficient_denominator = 1_int64

        if (a%kind_of(argument) == NK_FUNC) then
            if (a%nargs_of(argument) == 1) then
                if (chars(a%name_of(argument)) == "log") then
                    out = a%arg_of(argument, 1)
                    ok = .true.
                end if
            end if
            return
        end if
        if (a%kind_of(argument) /= NK_MUL) return

        do k = 1, a%nargs_of(argument)
            factor = a%arg_of(argument, k)
            if (a%kind_of(factor) == NK_FUNC) then
                if (a%nargs_of(factor) == 1) then
                    if (chars(a%name_of(factor)) == "log") then
                        if (log_id /= 0) return
                        log_id = factor
                        cycle
                    end if
                end if
            end if
            call exact_value(a, factor, numerator, denominator, exact)
            if (.not. exact) return
            call fraction_mul(coefficient_numerator, coefficient_denominator, &
                numerator, denominator, product_numerator, product_denominator, &
                product_ok)
            if (.not. product_ok) return
            coefficient_numerator = product_numerator
            coefficient_denominator = product_denominator
        end do
        if (log_id == 0) return
        if (coefficient_denominator == 1_int64) then
            out = simplify_power(a, a%arg_of(log_id, 1), &
                a%int(coefficient_numerator))
        else
            out = simplify_power(a, a%arg_of(log_id, 1), &
                a%rat(coefficient_numerator, coefficient_denominator))
        end if
        ok = .true.
    end subroutine exp_log_power

    function add_pair(a, left, right) result(out)
        type(arena_t), intent(inout) :: a
        integer, intent(in)           :: left, right
        integer                       :: out
        integer                       :: pair(2)

        pair(1) = left
        pair(2) = right
        out = simplify_add(a, pair)
    end function add_pair

    function mul_pair(a, left, right) result(out)
        type(arena_t), intent(inout) :: a
        integer, intent(in)           :: left, right
        integer                       :: out
        integer                       :: pair(2)

        pair(1) = left
        pair(2) = right
        out = simplify_mul(a, pair)
    end function mul_pair

    function is_exp_node(a, id) result(yes)
        type(arena_t), intent(in) :: a
        integer, intent(in)       :: id
        logical                   :: yes

        yes = .false.
        if (a%kind_of(id) /= NK_FUNC) return
        if (a%nargs_of(id) /= 1) return
        yes = chars(a%name_of(id)) == "exp"
    end function is_exp_node

    recursive function formal_exp_argument(a, id) result(yes)
        type(arena_t), intent(in) :: a
        integer, intent(in)       :: id
        logical                   :: yes
        integer                   :: k

        yes = .false.
        select case (a%kind_of(id))
        case (NK_INT, NK_RAT, NK_BIG_INT, NK_BIG_RAT, NK_SYM)
            yes = .true.
        case (NK_ADD, NK_MUL)
            yes = .true.
            do k = 1, a%nargs_of(id)
                if (.not. formal_exp_argument(a, a%arg_of(id, k))) then
                    yes = .false.
                    return
                end if
            end do
        end select
    end function formal_exp_argument

    recursive function contextual_id(a, id, context, memo, done, limit) result(out)
        type(arena_t), target, intent(inout) :: a
        integer,       intent(in)    :: id
        type(assumption_context_t), intent(in) :: context
        integer,       intent(inout) :: memo(:)
        logical,       intent(inout) :: done(:)
        type(resource_limit_t), intent(inout), optional :: limit
        integer                      :: out
        type(expr_t) :: base_expression
        integer, allocatable :: children(:)
        integer :: k, exponent_id, base_id
        logical :: square, definitely_zero, definitely_negative
        logical :: definitely_nonpositive, definitely_positive
        logical :: definitely_nonnegative, real_valued
        integer :: abs_argument(1)
        integer :: negative_pair(2)
        logical :: refused
        logical :: applied
        character(:), allocatable :: reason

        if (present(limit)) then
            call resource_visit(limit, "simplify", refused, reason)
            if (refused) then
                out = id
                return
            end if
        end if

        if (done(id)) then
            out = memo(id)
            return
        end if

        select case (a%kind_of(id))
        case (NK_ADD)
            allocate (children(a%nargs_of(id)))
            do k = 1, size(children)
                children(k) = contextual_id(a, a%arg_of(id, k), context, &
                    memo, done, limit)
            end do
            out = simplify_add(a, children)
        case (NK_MUL)
            allocate (children(a%nargs_of(id)))
            do k = 1, size(children)
                children(k) = contextual_id(a, a%arg_of(id, k), context, &
                    memo, done, limit)
            end do
            out = a%mul(children)
        case (NK_POW)
            base_id = contextual_id(a, a%arg_of(id, 1), context, memo, done, limit)
            exponent_id = contextual_id(a, a%arg_of(id, 2), context, memo, done, limit)
            out = a%pow(base_id, exponent_id)
            call try_positive_power_flatten(a, base_id, exponent_id, context, &
                out, applied)
        case (NK_FUNC)
            allocate (children(a%nargs_of(id)))
            do k = 1, size(children)
                children(k) = contextual_id(a, a%arg_of(id, k), context, &
                    memo, done, limit)
            end do
            out = a%func(chars(a%name_of(id)), children)

            if (size(children) > 0) then
                base_expression%a => a
                base_expression%id = children(1)
                base_expression%generation = a%generation_value()
                if (chars(a%name_of(id)) == "abs") then
                    definitely_zero = implied_fact(context, base_expression, FACT_ZERO)
                    definitely_negative = implied_fact(context, base_expression, FACT_NEGATIVE)
                    definitely_nonpositive = implied_fact(context, base_expression, &
                        FACT_NONPOSITIVE)
                    definitely_positive = implied_fact(context, base_expression, FACT_POSITIVE)
                    definitely_nonnegative = implied_fact(context, base_expression, &
                        FACT_NONNEGATIVE)
                    if (definitely_zero) then
                        out = a%int(0_int64)
                    else if (definitely_negative .or. definitely_nonpositive) then
                        negative_pair(1) = a%int(-1_int64)
                        negative_pair(2) = children(1)
                        out = simplify_mul(a, negative_pair)
                    else if (definitely_positive .or. definitely_nonnegative) then
                        out = children(1)
                    end if
                end if
                call try_log_exp_composition(a, chars(a%name_of(id)), children(1), &
                    context, out, applied)
                if (chars(a%name_of(id)) == "sqrt") then
                    if (a%kind_of(children(1)) == NK_POW) then
                        call is_square_power(a, children(1), base_id, square)
                        if (square) then
                            base_expression%id = base_id
                            definitely_zero = implied_fact(context, base_expression, FACT_ZERO)
                            definitely_negative = implied_fact(context, base_expression, &
                                FACT_NEGATIVE)
                            definitely_nonpositive = implied_fact(context, base_expression, &
                                FACT_NONPOSITIVE)
                            definitely_positive = implied_fact(context, base_expression, &
                                FACT_POSITIVE)
                            definitely_nonnegative = implied_fact(context, base_expression, &
                                FACT_NONNEGATIVE)
                            real_valued = implied_fact(context, base_expression, FACT_REAL)
                            if (definitely_zero) then
                                out = a%int(0_int64)
                            else if (definitely_positive .or. definitely_nonnegative) then
                                out = base_id
                            else if (definitely_negative .or. definitely_nonpositive) then
                                negative_pair(1) = a%int(-1_int64)
                                negative_pair(2) = base_id
                                out = simplify_mul(a, negative_pair)
                            else if (real_valued) then
                                abs_argument(1) = base_id
                                out = a%func("abs", abs_argument)
                            end if
                        end if
                    else if (a%kind_of(children(1)) == NK_MUL) then
                        call split_root_of_product(a, children(1), context, out)
                    end if
                end if
            end if
        case default
            out = id
        end select

        done(id) = .true.
        memo(id) = out
    end function contextual_id

    !> sqrt(f_1 ... f_n) = sqrt(f_1) ... sqrt(f_n) when every f_i is
    !> nonnegative, with sqrt(b**(2k)) = b**k, (-b)**k or abs(b)**k by the
    !> sign of b. out is unchanged unless some factor loses its root.
    subroutine split_root_of_product(a, product, context, out)
        type(arena_t), target, intent(inout) :: a
        integer, intent(in) :: product
        type(assumption_context_t), intent(in) :: context
        integer, intent(inout) :: out
        type(expr_t) :: factor_expression, base_expression
        integer, allocatable :: roots(:)
        integer :: k, factor, base, half, one(1), pair(2)
        integer(int64) :: n, d
        logical :: exact, changed

        factor_expression%a => a
        factor_expression%generation = a%generation_value()
        base_expression = factor_expression
        allocate (roots(a%nargs_of(product)))
        changed = .false.
        do k = 1, a%nargs_of(product)
            factor = a%arg_of(product, k)
            factor_expression%id = factor
            if (.not. implied_fact(context, factor_expression, FACT_NONNEGATIVE)) return
            one(1) = factor
            roots(k) = a%func("sqrt", one)
            if (a%kind_of(factor) /= NK_POW) cycle
            call exact_value(a, a%arg_of(factor, 2), n, d, exact)
            if (.not. exact .or. d /= 1_int64 .or. mod(n, 2_int64) /= 0_int64) cycle
            base = a%arg_of(factor, 1)
            half = a%int(n/2_int64)
            base_expression%id = base
            if (implied_fact(context, base_expression, FACT_NONNEGATIVE)) then
                roots(k) = simplify_power(a, base, half)
            else if (implied_fact(context, base_expression, FACT_NONPOSITIVE)) then
                pair(1) = a%int(-1_int64)
                pair(2) = base
                roots(k) = simplify_power(a, simplify_mul(a, pair), half)
            else if (implied_fact(context, base_expression, FACT_REAL)) then
                one(1) = base
                roots(k) = simplify_power(a, a%func("abs", one), half)
            else
                cycle
            end if
            changed = .true.
        end do
        if (changed) out = simplify_mul(a, roots)
    end subroutine split_root_of_product

    !> `(a**p)**q = a**(p*q)` for rational `p`, `q`, when `a` is positive.
    !>
    !> The restriction is the point. On an arbitrary base the identity is
    !> false -- `((-1)**2)**(1/2)` is `1` while `(-1)**1` is `-1` -- because
    !> the outer fractional power takes a principal branch that the inner one
    !> has already left. So `simplify_power` refuses every fractional
    !> exponent outright, and without a contextual rewrite an expression that
    !> reaches a fractional power twice can never close. That shape is
    !> ordinary: solving `x**(-3/2) c = 1` returns `x = c**(2/3)`, and
    !> substituting it back produces exactly `(c**(2/3))**(-3/2)`.
    !>
    !> Positivity is required, not merely non-negativity: `0**(-1)` has no
    !> value, so a base that might be zero cannot be flattened through a
    !> negative combined exponent.
    subroutine try_positive_power_flatten(a, base, exponent_id, context, out, &
            applied)
        type(arena_t), target, intent(inout) :: a
        integer, intent(in) :: base, exponent_id
        type(assumption_context_t), intent(in) :: context
        integer, intent(inout) :: out
        logical, intent(out) :: applied
        type(expr_t) :: inner_expression
        integer :: inner_base
        integer(int64) :: n_outer, d_outer, n_inner, d_inner
        integer(int64) :: n_combined, d_combined
        logical :: exact_outer, exact_inner, exact

        applied = .false.
        if (a%kind_of(base) /= NK_POW) return
        call exact_value(a, exponent_id, n_outer, d_outer, exact_outer)
        if (.not. exact_outer) return
        call exact_value(a, a%arg_of(base, 2), n_inner, d_inner, exact_inner)
        if (.not. exact_inner) return

        inner_base = a%arg_of(base, 1)
        inner_expression%a => a
        inner_expression%id = inner_base
        inner_expression%generation = a%generation_value()
        if (.not. implied_fact(context, inner_expression, FACT_POSITIVE)) return

        call checked_mul(n_outer, n_inner, n_combined, exact)
        if (.not. exact) return
        call checked_mul(d_outer, d_inner, d_combined, exact)
        if (.not. exact) return

        out = simplify_power(a, inner_base, a%rat(n_combined, d_combined))
        applied = .true.
    end subroutine try_positive_power_flatten

    subroutine is_square_power(a, id, base, square)
        type(arena_t), intent(in)  :: a
        integer,       intent(in)  :: id
        integer,       intent(out) :: base
        logical,       intent(out) :: square
        integer(int64) :: exponent, den
        logical :: exact

        base = id
        square = .false.
        if (a%kind_of(id) /= NK_POW) return
        call exact_value(a, a%arg_of(id, 2), exponent, den, exact)
        if (.not. exact) return
        if (den /= 1_int64) return
        if (exponent /= 2_int64) return
        base = a%arg_of(id, 1)
        square = .true.
    end subroutine is_square_power

    !> The collected sum of `operands`, with c*rest*sin(u)**2 + c*rest*cos(u)**2
    !> replaced by c*rest. Only simplify applies the identity; expand and the
    !> other operations collect like terms alone. Each replacement removes two
    !> squares, so the loop ends.
    function simplify_sum(a, operands) result(out)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: operands(:)
        integer                      :: out
        integer, allocatable :: terms(:)
        integer :: k, j, count

        out = simplify_add(a, operands)
        do
            if (a%kind_of(out) /= NK_ADD) return
            count = a%nargs_of(out)
            allocate (terms(count))
            do k = 1, count
                terms(k) = a%arg_of(out, k)
            end do
            if (.not. pythagorean_pair(a, terms, k, j)) return
            terms(k) = pythagorean_rest(a, terms(k))
            terms(j:count - 1) = terms(j + 1:count)
            out = simplify_add(a, terms(:count - 1))
            deallocate (terms)
        end do
    end function simplify_sum

    !> Terms k < j that are c*rest*sin(u)**2 and c*rest*cos(u)**2. Each term
    !> is examined once, and sums with fewer than two squares return at once.
    logical function pythagorean_pair(a, terms, k, j) result(found)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: terms(:)
        integer, intent(out) :: k, j
        integer, allocatable :: which(:), argument(:), rest(:)
        integer :: i, squares

        found = .false.
        k = 0
        j = 0
        squares = 0
        do i = 1, size(terms)
            if (might_hold_trig_square(a, terms(i))) squares = squares + 1
        end do
        if (squares < 2) return
        allocate (which(size(terms)), argument(size(terms)), rest(size(terms)))
        do i = 1, size(terms)
            if (.not. trig_square(a, terms(i), which(i), argument(i), rest(i))) which(i) = 0
        end do
        do k = 1, size(terms)
            if (which(k) == 0) cycle
            do j = k + 1, size(terms)
                if (which(j) == 0 .or. which(j) == which(k)) cycle
                if (argument(j) == argument(k) .and. rest(j) == rest(k)) then
                    found = .true.
                    return
                end if
            end do
        end do
    end function pythagorean_pair

    !> A cheap filter: a square of a function, alone or as a factor.
    logical function might_hold_trig_square(a, term) result(yes)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: term
        integer :: which, argument, k

        yes = square_of_trig(a, term, which, argument)
        if (yes .or. a%kind_of(term) /= NK_MUL) return
        do k = 1, a%nargs_of(term)
            if (square_of_trig(a, a%arg_of(term, k), which, argument)) then
                yes = .true.
                return
            end if
        end do
    end function might_hold_trig_square

    !> Whether `term` is rest*sin(u)**2 (which = 1) or rest*cos(u)**2
    !> (which = 2), with rest the product of the other factors.
    logical function trig_square(a, term, which, argument, rest) result(yes)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: term
        integer, intent(out) :: which, argument, rest
        integer, allocatable :: others(:)
        integer :: k, n, factor

        yes = .false.
        which = 0
        argument = 0
        rest = 0
        if (a%kind_of(term) == NK_MUL) then
            allocate (others(a%nargs_of(term)))
            n = 0
            do k = 1, a%nargs_of(term)
                factor = a%arg_of(term, k)
                if (which == 0 .and. square_of_trig(a, factor, which, argument)) cycle
                n = n + 1
                others(n) = factor
            end do
            if (which == 0) return
            if (n == 1) then
                rest = others(1)
            else
                rest = a%mul(others(:n))
            end if
        else
            if (.not. square_of_trig(a, term, which, argument)) return
            rest = a%int(1_int64)
        end if
        yes = .true.
    end function trig_square

    logical function square_of_trig(a, id, which, argument) result(yes)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        integer, intent(out) :: which, argument
        integer :: base, exponent

        yes = .false.
        which = 0
        argument = 0
        if (a%kind_of(id) /= NK_POW) return
        base = a%arg_of(id, 1)
        exponent = a%arg_of(id, 2)
        if (a%kind_of(exponent) /= NK_INT) return
        if (a%num_of(exponent) /= 2_int64) return
        if (a%kind_of(base) /= NK_FUNC) return
        if (a%nargs_of(base) /= 1) return
        select case (chars(a%name_of(base)))
        case ("sin")
            which = 1
        case ("cos")
            which = 2
        case default
            return
        end select
        argument = a%arg_of(base, 1)
        yes = .true.
    end function square_of_trig

    integer function pythagorean_rest(a, term) result(rest)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: term
        integer :: which, argument

        if (.not. trig_square(a, term, which, argument, rest)) rest = term
    end function pythagorean_rest

    recursive function simplify_add(a, operands) result(out)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: operands(:)
        integer                      :: out
        integer, allocatable :: terms(:), bases(:), result(:), filtered(:), opened(:)
        type(exact_coefficient_t), allocatable :: coefficients(:)
        type(exact_coefficient_t) :: coefficient, coefficient2, sum_coefficient
        logical, allocatable :: top_live(:)
        integer :: flat, i, j, count, base, base2, term, remaining
        integer :: pair(2)
        logical :: exact, exact2, combined

        if (has_nan_operand(a, operands)) then
            out = nan_node(a)
            return
        end if
        call simplify_domain_add(a, operands, out, exact)
        if (exact) return
        if (opens_cancelling_sum(a, operands, opened)) then
            out = simplify_add(a, opened)
            return
        end if

        ! Binary additions are the dominant shape produced by the public
        ! operators. Resolve the only binary rewrite that needs coefficient
        ! extraction without building the general live/filtered work arrays;
        ! larger sums retain the full like-term collector below.
        if (size(operands) == 2) then
            if (is_zero_id(a, operands(1))) then
                out = operands(2)
                return
            end if
            if (is_zero_id(a, operands(2))) then
                out = operands(1)
                return
            end if
            pair(1) = operands(1)
            pair(2) = operands(2)
            flat = a%add(pair)
            if (a%kind_of(flat) /= NK_ADD) then
                out = flat
                return
            end if
            if (a%nargs_of(flat) == 2) then
                call split_coefficient(a, operands(1), base, coefficient, exact)
                exact2 = .false.
                if (exact) then
                    call split_coefficient(a, operands(2), base2, coefficient2, exact2)
                end if
                if (exact) then
                    if (exact2) then
                        if (base == base2) then
                            call coefficient_add(a, coefficient, coefficient2, &
                                sum_coefficient, combined)
                            if (combined) then
                                if (coefficient_is_zero(sum_coefficient)) then
                                    out = a%int(0_int64)
                                else
                                    term = coefficient_node(a, sum_coefficient)
                                    if (base /= 0) then
                                        if (coefficient_is_one(sum_coefficient)) then
                                            term = base
                                        else
                                            pair(1) = term
                                            pair(2) = base
                                            term = a%mul(pair)
                                        end if
                                    end if
                                    out = term
                                end if
                                return
                            end if
                        end if
                    end if
                end if
                out = flat
                return
            end if
        end if

        ! Preserve a composite term long enough to cancel its explicit
        ! negative. Flattening u + (-u) first would splice u's children into
        ! the outer sum and hide that the two operands are opposites.
        if (size(operands) >= 4) then
            base = operands(1)
            if (a%kind_of(base) == NK_SYM) then
                combined = .true.
                do i = 2, size(operands)
                    if (operands(i) /= base) then
                        combined = .false.
                        exit
                    end if
                end do
                if (combined) then
                    pair(1) = a%int(int(size(operands), int64))
                    pair(2) = base
                    out = a%mul(pair)
                    return
                end if
            end if
        end if

        allocate (top_live(size(operands)), source=.true.)
        do i = 1, size(operands)
            if (.not. top_live(i)) cycle
            call split_coefficient(a, operands(i), base, coefficient, exact)
            if (.not. exact) cycle
            do j = i + 1, size(operands)
                if (.not. top_live(j)) cycle
                call split_coefficient(a, operands(j), base2, coefficient2, &
                    exact2)
                if (.not. exact2) cycle
                if (base2 /= base) cycle
                call coefficient_add(a, coefficient, coefficient2, &
                    sum_coefficient, exact2)
                if (.not. exact2) cycle
                if (.not. coefficient_is_zero(sum_coefficient)) cycle
                top_live(i) = .false.
                top_live(j) = .false.
                exit
            end do
        end do

        remaining = 0
        do i = 1, size(top_live)
            if (top_live(i)) remaining = remaining + 1
        end do
        if (remaining == 0) then
            out = a%int(0_int64)
            return
        end if
        allocate (filtered(remaining))
        j = 0
        do i = 1, size(operands)
            if (.not. top_live(i)) cycle
            j = j + 1
            filtered(j) = operands(i)
        end do

        flat = a%add(filtered)
        if (a%kind_of(flat) /= NK_ADD) then
            out = flat
            return
        end if

        allocate (terms(a%nargs_of(flat)))
        do i = 1, size(terms)
            terms(i) = a%arg_of(flat, i)
        end do
        allocate (bases(size(terms)), coefficients(size(terms)))
        count = 0

        do i = 1, size(terms)
            call split_coefficient(a, terms(i), base, coefficient, exact)
            if (.not. exact) then
                base = terms(i)
                coefficient = coefficient_one()
            end if

            combined = .false.
            do j = 1, count
                if (bases(j) /= base) cycle
                call coefficient_add(a, coefficients(j), coefficient, &
                    sum_coefficient, exact)
                if (.not. exact) then
                    ! Do not expose earlier coefficient rewrites when the
                    ! resource-bounded exact result cannot be interned.
                    out = flat
                    return
                end if
                coefficients(j) = sum_coefficient
                combined = .true.
                exit
            end do
            if (combined) cycle

            count = count + 1
            bases(count) = base
            coefficients(count) = coefficient
        end do

        allocate (result(count))
        j = 0
        do i = 1, count
            if (coefficient_is_zero(coefficients(i))) cycle
            term = coefficient_node(a, coefficients(i))
            if (bases(i) /= 0) then
                if (coefficient_is_one(coefficients(i))) then
                    term = bases(i)
                else
                    pair(1) = term
                    pair(2) = bases(i)
                    term = a%mul(pair)
                end if
            end if
            j = j + 1
            result(j) = term
        end do

        if (j == 0) then
            out = a%int(0_int64)
        else
            out = a%add(result(1:j))
        end if
    end function simplify_add

    !> Opens c*(s1 + s2 + ...) with an exact c into c*s1 + c*s2 + ... when
    !> one of the s_i is a like term of another operand, so that
    !> x - (x + 1/x) collects to -1/x. Sums without such a match stay closed,
    !> which keeps c*(a + b) as one product in generated code.
    recursive logical function opens_cancelling_sum(a, operands, opened) result(changed)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: operands(:)
        integer, allocatable, intent(out) :: opened(:)
        integer :: i, j, k, c, inner
        logical :: match

        changed = .false.
        ! The common case, no scaled sum with a match, allocates nothing.
        match = .false.
        do i = 1, size(operands)
            call scaled_sum(a, operands(i), c, inner)
            if (inner == 0) cycle
            do k = 1, a%nargs_of(inner)
                do j = 1, size(operands)
                    if (j == i) cycle
                    if (like_term(a, a%arg_of(inner, k), operands(j))) match = .true.
                end do
            end do
            if (match) exit
        end do
        if (.not. match) return
        allocate (opened(0))
        do i = 1, size(operands)
            call scaled_sum(a, operands(i), c, inner)
            match = .false.
            if (inner /= 0) then
                do k = 1, a%nargs_of(inner)
                    do j = 1, size(operands)
                        if (j == i) cycle
                        if (like_term(a, a%arg_of(inner, k), operands(j))) match = .true.
                    end do
                end do
            end if
            if (match) then
                do k = 1, a%nargs_of(inner)
                    opened = [opened, simplify_mul(a, [c, a%arg_of(inner, k)])]
                end do
                changed = .true.
            else
                opened = [opened, operands(i)]
            end if
        end do
    end function opens_cancelling_sum

    !> id = c*s for an exact c and a sum s (inner = s), else inner = 0.
    subroutine scaled_sum(a, id, c, inner)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        integer, intent(out) :: c, inner
        c = 0
        inner = 0
        if (a%kind_of(id) /= NK_MUL .or. a%nargs_of(id) /= 2) return
        if (is_exact_scalar_kind(a%kind_of(a%arg_of(id, 1))) .and. &
            a%kind_of(a%arg_of(id, 2)) == NK_ADD) then
            c = a%arg_of(id, 1)
            inner = a%arg_of(id, 2)
        else if (is_exact_scalar_kind(a%kind_of(a%arg_of(id, 2))) .and. &
            a%kind_of(a%arg_of(id, 1)) == NK_ADD) then
            c = a%arg_of(id, 2)
            inner = a%arg_of(id, 1)
        end if
    end subroutine scaled_sum

    !> u and v differ by an exact factor at most.
    logical function like_term(a, u, v) result(yes)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: u, v
        yes = unscaled(a, u) == unscaled(a, v)
    end function like_term

    integer function unscaled(a, id) result(base)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        base = id
        if (a%kind_of(id) /= NK_MUL .or. a%nargs_of(id) /= 2) return
        if (is_exact_scalar_kind(a%kind_of(a%arg_of(id, 1)))) then
            base = a%arg_of(id, 2)
        else if (is_exact_scalar_kind(a%kind_of(a%arg_of(id, 2)))) then
            base = a%arg_of(id, 1)
        end if
    end function unscaled

    function factor_common_add_node(a, id) result(out)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: id
        integer                      :: out, i
        integer, allocatable         :: terms(:)

        if (a%kind_of(id) /= NK_ADD) then
            out = id
            return
        end if
        allocate (terms(a%nargs_of(id)))
        do i = 1, size(terms)
            terms(i) = a%arg_of(id, i)
        end do
        out = factor_common_add(a, terms)
    end function factor_common_add_node

    function factor_common_add(a, terms) result(out)
        ! Pull a common positive rational factor from an exact sum.  This is
        ! a canonicalization, not a heuristic simplification: every term is
        ! multiplied by the reciprocal factor before the factored product is
        ! built.  It makes exact polynomial forms independent of whether the
        ! parser attached decimal-looking rational constants to each term or
        ! to the whole denominator.
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: terms(:)
        integer                      :: out, i, base, term, inner
        integer(int64)               :: common_n, common_d, n, d, gcd_n, gcd_d
        integer(int64)               :: lcm_d
        integer, allocatable         :: normalized(:)
        integer                      :: pair(2)
        type(exact_coefficient_t)    :: coefficient, inverse, scaled
        logical                      :: exact, ok, changed

        if (size(terms) < 2) then
            out = a%add(terms)
            return
        end if

        common_n = 0_int64
        common_d = 1_int64
        do i = 1, size(terms)
            call split_coefficient(a, terms(i), base, coefficient, exact)
            if (.not. exact .or. .not. coefficient%compact) then
                out = a%add(terms)
                return
            end if
            n = coefficient%numerator
            d = coefficient%denominator
            if (n == MIN_I64) then
                out = a%add(terms)
                return
            end if
            if (n == 0_int64) cycle
            if (common_n == 0_int64) then
                common_n = abs(n)
            else
                common_n = gcd_positive(common_n, abs(n))
            end if
            gcd_d = gcd_positive(common_d, d)
            call checked_mul(common_d/gcd_d, d, lcm_d, ok)
            if (.not. ok) then
                out = a%add(terms)
                return
            end if
            common_d = lcm_d
        end do

        if (common_n == 0_int64) then
            out = a%add(terms)
            return
        end if
        changed = common_n /= common_d
        if (.not. changed) then
            out = a%add(terms)
            return
        end if

        inverse = coefficient_one()
        inverse%numerator = common_d
        inverse%denominator = common_n
        allocate (normalized(size(terms)))
        do i = 1, size(terms)
            call split_coefficient(a, terms(i), base, coefficient, exact)
            if (.not. exact) then
                out = a%add(terms)
                return
            end if
            call coefficient_mul(a, coefficient, inverse, scaled, ok)
            if (.not. ok) then
                out = a%add(terms)
                return
            end if
            term = coefficient_node(a, scaled)
            if (base /= 0) then
                if (coefficient_is_one(scaled)) then
                    term = base
                else
                    pair(1) = term
                    pair(2) = base
                    term = a%mul(pair)
                end if
            end if
            normalized(i) = term
        end do

        ! Run the ordinary like-term cancellation on the normalized inner
        ! sum.  Factoring before that pass would hide x + 1 - x inside a
        ! product and can make downstream coefficient extraction refuse a
        ! polynomial that was previously recognized.
        inner = simplify_add(a, normalized)
        pair(1) = a%rat(common_n, common_d)
        pair(2) = inner
        out = a%mul(pair)
    end function factor_common_add

    subroutine split_coefficient(a, id, base, coefficient, exact)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: id
        integer,       intent(out)   :: base
        type(exact_coefficient_t), intent(out) :: coefficient
        logical,       intent(out)   :: exact
        integer, allocatable :: factors(:)
        type(exact_coefficient_t) :: factor_coefficient, product
        integer :: i, nf, factor
        logical :: product_ok

        if (is_exact_scalar_kind(a%kind_of(id))) then
            base = 0
            call coefficient_from_node(a, id, coefficient, exact)
            return
        end if

        if (a%kind_of(id) /= NK_MUL) then
            base = id
            coefficient = coefficient_one()
            exact = .true.
            return
        end if

        allocate (factors(a%nargs_of(id)))
        nf = 0
        coefficient = coefficient_one()
        do i = 1, a%nargs_of(id)
            factor = a%arg_of(id, i)
            if (is_exact_scalar_kind(a%kind_of(factor))) then
                call coefficient_from_node(a, factor, factor_coefficient, &
                    product_ok)
                if (product_ok) then
                    call coefficient_mul(a, coefficient, factor_coefficient, &
                        product, product_ok)
                end if
                if (.not. product_ok) then
                    exact = .false.
                    base = id
                    return
                end if
                coefficient = product
            else
                nf = nf + 1
                factors(nf) = factor
            end if
        end do

        if (nf == 0) then
            base = 0
        else
            base = a%mul(factors(1:nf))
        end if
        exact = .true.
    end subroutine split_coefficient

    recursive function simplify_mul(a, operands) result(out)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: operands(:)
        integer                      :: out
        integer, allocatable :: factors(:), bases(:), result(:), originals(:), extra(:)
        logical, allocatable :: merged(:)
        integer(int64), allocatable :: exponents(:), denominators(:)
        type(exact_coefficient_t) :: numeric_product, factor_coefficient, product
        integer(int64) :: exponent, sum_exp, combined_exp
        integer(int64) :: den1, den2, den_sum
        integer :: flat, i, j, count, base, base2, scalars, gamma_count
        integer :: pair(2)
        logical :: exact, product_ok, combined, power_factor
        logical :: factors_one, factors_two

        if (has_nan_operand(a, operands)) then
            out = nan_node(a)
            return
        end if
        call simplify_domain_mul(a, operands, out, product_ok)
        if (product_ok) return

        ! Keep the common binary product on the stack. The general collector
        ! below handles arbitrary arity and repeated powers, but its factor,
        ! base, exponent, and result arrays are unnecessary for this shape.
        if (size(operands) == 2) then
            if (is_zero_id(a, operands(1)) .or. is_zero_id(a, operands(2))) then
                out = a%int(0_int64)
                return
            end if
            if (is_one_id(a, operands(1))) then
                out = operands(2)
                return
            end if
            if (is_one_id(a, operands(2))) then
                out = operands(1)
                return
            end if
            pair(1) = operands(1)
            pair(2) = operands(2)
            flat = a%mul(pair)
            if (a%kind_of(flat) /= NK_MUL) then
                out = flat
                return
            end if
            if (a%nargs_of(flat) == 2) then
                factors_one = is_exact_scalar_kind(a%kind_of(a%arg_of(flat, 1)))
                factors_two = is_exact_scalar_kind(a%kind_of(a%arg_of(flat, 2)))
                if (factors_one .or. factors_two) then
                    numeric_product = coefficient_one()
                    if (factors_one) then
                        call coefficient_from_node(a, a%arg_of(flat, 1), &
                            factor_coefficient, product_ok)
                        if (.not. product_ok) then
                            out = flat
                            return
                        end if
                        numeric_product = factor_coefficient
                    end if
                    if (factors_two) then
                        call coefficient_from_node(a, a%arg_of(flat, 2), &
                            factor_coefficient, product_ok)
                        if (.not. product_ok) then
                            out = flat
                            return
                        end if
                        call coefficient_mul(a, numeric_product, factor_coefficient, &
                            product, product_ok)
                        if (.not. product_ok) then
                            out = flat
                            return
                        end if
                        numeric_product = product
                    end if
                    if (coefficient_is_zero(numeric_product)) then
                        out = a%int(0_int64)
                    else if (factors_one .and. factors_two) then
                        out = coefficient_node(a, numeric_product)
                    else
                        if (factors_one) then
                            base = a%arg_of(flat, 2)
                        else
                            base = a%arg_of(flat, 1)
                        end if
                        if (coefficient_is_one(numeric_product)) then
                            out = base
                        else
                            pair(1) = coefficient_node(a, numeric_product)
                            pair(2) = base
                            out = a%mul(pair)
                        end if
                    end if
                    return
                end if
                call rational_power_factor(a, a%arg_of(flat, 1), base, exponent, &
                    den1, power_factor)
                call rational_power_factor(a, a%arg_of(flat, 2), base2, sum_exp, &
                    den2, combined)
                if (base == base2) then
                    ! z**p * z**q = z**(p + q) for principal powers.
                    call rational_add(exponent, den1, sum_exp, den2, &
                        combined_exp, den_sum, exact)
                    if (exact) then
                        out = merged_node(a, flat, base, combined_exp, den_sum, &
                            .true.)
                        return
                    end if
                end if
                if (a%arg_of(flat, 1) == a%arg_of(flat, 2)) then
                    out = a%pow(a%arg_of(flat, 1), a%int(2_int64))
                    return
                end if
                ! Two gamma functions may cancel to a polynomial in the general
                ! path below.
                if (.not. (gamma_like(a, base) .and. gamma_like(a, base2))) then
                    out = merge_symbolic_powers(a, flat)
                    return
                end if
            end if
        end if

        flat = a%mul(operands)
        if (a%kind_of(flat) /= NK_MUL) then
            out = flat
            return
        end if

        allocate (factors(a%nargs_of(flat)))
        do i = 1, size(factors)
            factors(i) = a%arg_of(flat, i)
        end do
        allocate (bases(size(factors)), exponents(size(factors)), &
            denominators(size(factors)), originals(size(factors)), &
            merged(size(factors)))

        numeric_product = coefficient_one()
        count = 0
        do i = 1, size(factors)
            if (is_exact_scalar_kind(a%kind_of(factors(i)))) then
                call coefficient_from_node(a, factors(i), factor_coefficient, &
                    product_ok)
                if (product_ok) then
                    call coefficient_mul(a, numeric_product, factor_coefficient, &
                        product, product_ok)
                end if
                if (.not. product_ok) then
                    ! Resource refusal is not an algebraic result: retain the
                    ! original multiplication without partial rewriting.
                    out = flat
                    return
                end if
                numeric_product = product
                cycle
            end if

            call rational_power_factor(a, factors(i), base, exponent, den1, &
                power_factor)

            combined = .false.
            do j = 1, count
                if (bases(j) /= base) cycle
                call rational_add(exponents(j), denominators(j), exponent, den1, &
                    sum_exp, den_sum, exact)
                if (.not. exact) cycle
                exponents(j) = sum_exp
                denominators(j) = den_sum
                merged(j) = .true.
                combined = .true.
                exit
            end do
            if (combined) cycle

            count = count + 1
            bases(count) = base
            exponents(count) = exponent
            denominators(count) = den1
            originals(count) = factors(i)
            merged(count) = .false.
        end do

        if (coefficient_is_zero(numeric_product)) then
            out = a%int(0_int64)
            return
        end if

        gamma_count = 0
        do i = 1, count
            if (gamma_like(a, bases(i))) gamma_count = gamma_count + 1
        end do
        if (gamma_count >= 2) then
            call cancel_gamma_ratios(a, bases, exponents, denominators, count, extra)
            if (size(extra) > 0) then
                allocate (result(count + 1 + size(extra)))
                j = 0
                if (.not. coefficient_is_one(numeric_product)) then
                    j = j + 1
                    result(j) = coefficient_node(a, numeric_product)
                end if
                do i = 1, count
                    if (exponents(i) == 0_int64) cycle
                    j = j + 1
                    result(j) = merged_node(a, originals(i), bases(i), exponents(i), &
                        denominators(i), merged(i))
                end do
                result(j + 1:j + size(extra)) = extra
                out = simplify_mul(a, result(1:j + size(extra)))
                return
            end if
        end if

        allocate (result(count + 1))
        j = 0
        if (.not. coefficient_is_one(numeric_product)) then
            j = j + 1
            result(j) = coefficient_node(a, numeric_product)
        end if
        do i = 1, count
            if (exponents(i) == 0_int64) cycle
            j = j + 1
            result(j) = merged_node(a, originals(i), bases(i), exponents(i), &
                denominators(i), merged(i))
        end do

        if (j == 0) then
            out = a%int(1_int64)
        else
            ! Merged powers can become numbers, sqrt(2)*sqrt(2) = 2, after the
            ! numeric coefficient was taken out: fold them into it.
            scalars = 0
            do i = 1, j
                if (is_exact_scalar_kind(a%kind_of(result(i)))) scalars = scalars + 1
            end do
            if (scalars >= 2) then
                out = simplify_mul(a, result(1:j))
                return
            end if
            out = a%mul(result(1:j))
        end if
        out = merge_symbolic_powers(a, out)
    end function simplify_mul


    !> z**a * z**b = z**(a + b) and (z**a)**n = z**(a*n) for integer n, which
    !> hold for principal powers of any z, also when a and b are symbolic:
    !> x**(k + 1)/x**k is x and 2**(k + 1)/2**k is 2. Exact exponents are
    !> merged by simplify_mul already; this pass runs only when a factor has
    !> a symbolic exponent.
    recursive function merge_symbolic_powers(a, id) result(out)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: id
        integer :: out
        integer, allocatable :: bases(:), exponents(:), merged(:), group(:)
        logical, allocatable :: used(:)
        integer :: n, i, j, m, count, e
        logical :: symbolic, changed

        out = id
        if (a%kind_of(id) /= NK_MUL) return
        n = a%nargs_of(id)
        allocate (bases(n), exponents(n))
        symbolic = .false.
        do i = 1, n
            call power_parts(a, a%arg_of(id, i), bases(i), exponents(i))
            if (.not. is_exact_scalar_kind(a%kind_of(exponents(i)))) symbolic = .true.
        end do
        if (.not. symbolic) return
        allocate (used(n), merged(n), group(n))
        used = .false.
        changed = .false.
        count = 0
        do i = 1, n
            if (used(i)) cycle
            m = 1
            group(1) = exponents(i)
            do j = i + 1, n
                if (used(j) .or. bases(j) /= bases(i)) cycle
                m = m + 1
                group(m) = exponents(j)
                used(j) = .true.
            end do
            count = count + 1
            if (m == 1) then
                merged(count) = a%arg_of(id, i)
                cycle
            end if
            changed = .true.
            e = simplify_add(a, linear_terms(a, group(:m)))
            if (is_zero_id(a, e)) then
                merged(count) = a%int(1_int64)
            else if (bases(i) == exp_base) then
                merged(count) = a%func("exp", [e])
            else if (is_one_id(a, e)) then
                merged(count) = bases(i)
            else
                merged(count) = a%pow(bases(i), e)
            end if
        end do
        if (changed) out = simplify_mul(a, merged(:count))
    end function merge_symbolic_powers

    logical function is_e_constant(a, id) result(yes)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        yes = .false.
        if (a%kind_of(id) /= NK_CONST) return
        yes = chars(a%name_of(id)) == "e"
    end function is_e_constant

    !> (p/q)**(m/n) for a positive rational p/q as c*d**(m/n)/q' with the
    !> largest n-th power taken out of p*q**(n-1): sqrt(8) = 2*sqrt(2),
    !> (16/5)**(1/2) = 4*sqrt(5)/5, 24**(1/3) = 2*3**(1/3). ok is .false.
    !> when nothing comes out or a number overflows.
    recursive subroutine extract_radical(a, base, m_in, n, as_sqrt, out, ok)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: base
        integer(int64), intent(in) :: m_in, n
        logical, intent(in) :: as_sqrt
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer(int64) :: p, q, m, big, c, d, k, kn, whole, rest, cm, qm
        integer(int64), parameter :: limit = 10_int64**12
        logical :: exact
        integer :: radical, coefficient

        ok = .false.
        out = base
        call exact_value(a, base, p, q, exact)
        if (.not. exact .or. p <= 0_int64 .or. n < 2_int64) return
        m = m_in
        if (m < 0_int64) then
            ! (p/q)**(-m/n) = (q/p)**(m/n)
            k = p
            p = q
            q = k
            m = -m
        end if
        ! (p/q)**(1/n) = (p*q**(n-1))**(1/n)/q
        big = p
        do k = 1, n - 1
            if (big > limit/q) return
            big = big*q
        end do
        c = 1
        d = big
        k = 2
        do
            if (k > 1000000_int64) exit
            kn = k**n
            if (kn > d) exit
            do while (mod(d, kn) == 0_int64)
                d = d/kn
                c = c*k
            end do
            k = k + 1
        end do
        if (c == 1_int64 .and. q == 1_int64) return
        ! value = (c*d**(1/n)/q)**m = c**m*d**(m/n)/q**m
        whole = m/n
        rest = mod(m, n)
        cm = 1
        qm = 1
        do k = 1, m
            if (cm > limit/c .or. qm > limit/q) return
            cm = cm*c
            qm = qm*q
        end do
        do k = 1, whole
            if (cm > limit/d) return
            cm = cm*d
        end do
        k = gcd_i64(cm, qm)
        coefficient = a%rat(cm/k, qm/k)
        if (qm/k == 1_int64) coefficient = a%int(cm/k)
        if (rest == 0_int64 .or. d == 1_int64) then
            out = coefficient
        else if (as_sqrt .and. rest == 1_int64 .and. n == 2_int64) then
            radical = a%func("sqrt", [a%int(d)])
            out = simplify_mul(a, [coefficient, radical])
        else
            radical = a%pow(a%int(d), a%rat(rest, n))
            out = simplify_mul(a, [coefficient, radical])
        end if
        ok = out /= base
    end subroutine extract_radical

    !> 1/(a + b*sqrt(c)) as (a - b*sqrt(c))/(a**2 - b**2*c) for exact a and b
    !> and a positive integer c that is not a square.
    recursive subroutine rationalised(a, base, out, ok)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: base
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer :: k, term, rational_part, surd_part, coefficient, radicand, conjugate
        integer :: norm
        integer(int64) :: num_c, den_c
        logical :: exact

        ok = .false.
        out = base
        if (a%kind_of(base) /= NK_ADD .or. a%nargs_of(base) /= 2) return
        rational_part = 0
        surd_part = 0
        do k = 1, 2
            term = a%arg_of(base, k)
            if (is_exact_scalar_kind(a%kind_of(term))) then
                rational_part = term
            else
                surd_part = term
            end if
        end do
        if (rational_part == 0 .or. surd_part == 0) return
        coefficient = a%int(1_int64)
        radicand = surd_part
        if (a%kind_of(surd_part) == NK_MUL .and. a%nargs_of(surd_part) == 2) then
            if (is_exact_scalar_kind(a%kind_of(a%arg_of(surd_part, 1)))) then
                coefficient = a%arg_of(surd_part, 1)
                radicand = a%arg_of(surd_part, 2)
            end if
        end if
        if (is_sqrt_node(a, radicand)) then
            radicand = a%arg_of(radicand, 1)
        else if (a%kind_of(radicand) == NK_POW) then
            call exact_value(a, a%arg_of(radicand, 2), num_c, den_c, exact)
            if (.not. exact .or. num_c /= 1_int64 .or. den_c /= 2_int64) return
            radicand = a%arg_of(radicand, 1)
        else
            return
        end if
        call exact_value(a, radicand, num_c, den_c, exact)
        if (.not. exact .or. den_c /= 1_int64 .or. num_c <= 0_int64) return
        conjugate = simplify_add(a, [rational_part, simplify_mul(a, [a%int(-1_int64), &
            surd_part])])
        norm = simplify_add(a, [simplify_mul(a, [rational_part, rational_part]), &
            simplify_mul(a, [a%int(-1_int64), coefficient, coefficient, radicand])])
        if (is_zero_id(a, norm)) return
        out = simplify_mul(a, [conjugate, simplify_power(a, norm, a%int(-1_int64))])
        ok = .true.
    end subroutine rationalised

    !> The summands of `terms`, with sums and c*(sum) for an exact c opened,
    !> so that k - (k + 1) collects to -1.
    recursive function linear_terms(a, terms) result(flat)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: terms(:)
        integer, allocatable :: flat(:)
        integer :: i, j, t, c, s
        allocate (flat(0))
        do i = 1, size(terms)
            t = terms(i)
            if (a%kind_of(t) == NK_ADD) then
                do j = 1, a%nargs_of(t)
                    flat = [flat, a%arg_of(t, j)]
                end do
            else if (a%kind_of(t) == NK_MUL .and. a%nargs_of(t) == 2) then
                c = a%arg_of(t, 1)
                s = a%arg_of(t, 2)
                if (a%kind_of(c) == NK_ADD) then
                    c = a%arg_of(t, 2)
                    s = a%arg_of(t, 1)
                end if
                if (is_exact_scalar_kind(a%kind_of(c)) .and. a%kind_of(s) == NK_ADD) then
                    do j = 1, a%nargs_of(s)
                        flat = [flat, simplify_mul(a, [c, a%arg_of(s, j)])]
                    end do
                else
                    flat = [flat, t]
                end if
            else
                flat = [flat, t]
            end if
        end do
    end function linear_terms

    !> factor = base**exponent, flattening (z**a)**n for integer n. exp(u)
    !> and exp(u)**n have the base exp_base and the exponents u and n*u, so
    !> that exp(a)*exp(b) merges into exp(a + b).
    recursive subroutine power_parts(a, factor, base, exponent)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: factor
        integer, intent(out) :: base, exponent
        integer :: inner
        base = factor
        exponent = a%int(1_int64)
        if (is_exp_node(a, factor)) then
            base = exp_base
            exponent = a%arg_of(factor, 1)
            return
        end if
        if (is_e_constant(a, factor)) then
            base = exp_base
            return
        end if
        if (a%kind_of(factor) == NK_POW) then
            if (is_e_constant(a, a%arg_of(factor, 1))) then
                base = exp_base
                exponent = a%arg_of(factor, 2)
                return
            end if
        end if
        if (a%kind_of(factor) == NK_POW) then
            if (is_exp_node(a, a%arg_of(factor, 1)) .and. &
                a%kind_of(a%arg_of(factor, 2)) == NK_INT) then
                base = exp_base
                exponent = simplify_mul(a, [a%arg_of(factor, 2), &
                    a%arg_of(a%arg_of(factor, 1), 1)])
                return
            end if
        end if
        if (a%kind_of(factor) /= NK_POW) return
        base = a%arg_of(factor, 1)
        exponent = a%arg_of(factor, 2)
        do while (a%kind_of(exponent) == NK_INT .and. a%kind_of(base) == NK_POW)
            inner = base
            base = a%arg_of(inner, 1)
            exponent = simplify_mul(a, [a%arg_of(inner, 2), exponent])
        end do
    end subroutine power_parts

    !> base**(num/den) for a power with an exact exponent, else id**1.
    subroutine rational_power_factor(a, id, base, num, den, yes)
        type(arena_t), intent(in)  :: a
        integer,       intent(in)  :: id
        integer,       intent(out) :: base
        integer(int64), intent(out) :: num, den
        logical,       intent(out) :: yes
        logical :: exact
        integer(int64) :: doubled

        yes = .false.
        base = id
        num = 1_int64
        den = 1_int64
        if (is_sqrt_node(a, id)) then
            base = a%arg_of(id, 1)
            den = 2_int64
            yes = .true.
            return
        end if
        if (a%kind_of(id) /= NK_POW) return
        call exact_value(a, a%arg_of(id, 2), num, den, exact)
        if (.not. exact .or. den <= 0_int64) then
            num = 1_int64
            den = 1_int64
            return
        end if
        base = a%arg_of(id, 1)
        yes = .true.
        ! sqrt(x)**(p/q) = x**(p/(2q))
        if (is_sqrt_node(a, base)) then
            ! checked_mul zeroes its result before reading its inputs, so
            ! den cannot be passed as both.
            call checked_mul(den, 2_int64, doubled, exact)
            if (.not. exact) then
                base = id
                num = 1_int64
                den = 1_int64
                yes = .false.
                return
            end if
            den = doubled
            base = a%arg_of(base, 1)
            exact = .true.
            if (mod(num, 2_int64) == 0_int64) then
                num = num/2_int64
                den = den/2_int64
            end if
        end if
    end subroutine rational_power_factor

    logical function is_sqrt_node(a, id) result(yes)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id

        yes = .false.
        if (a%kind_of(id) /= NK_FUNC) return
        if (a%nargs_of(id) /= 1) return
        yes = chars(a%name_of(id)) == "sqrt"
    end function is_sqrt_node

    !> n1/d1 + n2/d2 in lowest terms, refusing int64 overflow.
    subroutine rational_add(n1, d1, n2, d2, n, d, exact)
        integer(int64), intent(in)  :: n1, d1, n2, d2
        integer(int64), intent(out) :: n, d
        logical,        intent(out) :: exact
        integer(int64) :: t1, t2, g

        n = 0_int64
        d = 1_int64
        call checked_mul(n1, d2, t1, exact)
        if (.not. exact) return
        call checked_mul(n2, d1, t2, exact)
        if (.not. exact) return
        call checked_add(t1, t2, n, exact)
        if (.not. exact) return
        call checked_mul(d1, d2, d, exact)
        if (.not. exact) return
        g = gcd_i64(abs(n), d)
        if (g > 1_int64) then
            n = n/g
            d = d/g
        end if
    end subroutine rational_add

    pure recursive function gcd_i64(x, y) result(g)
        integer(int64), intent(in) :: x, y
        integer(int64) :: g
        if (y == 0_int64) then
            g = x
        else
            g = gcd_i64(y, mod(x, y))
        end if
    end function gcd_i64

    !> base**(num/den), with the trivial exponents 0 and 1 removed.
    function power_node(a, base, num, den) result(out)
        type(arena_t), intent(inout) :: a
        integer,        intent(in)   :: base
        integer(int64), intent(in)   :: num, den
        integer :: out

        if (num == 0_int64) then
            out = a%int(1_int64)
        else if (den == 1_int64 .and. num == 1_int64) then
            out = base
        else if (den == 1_int64) then
            out = a%pow(base, a%int(num))
        else
            out = a%pow(base, a%rat(num, den))
        end if
    end function power_node

    !> The merged power, or the original factor when nothing was combined,
    !> so that sqrt(x) and x**(1/2) keep their own spelling.
    function merged_node(a, original, base, num, den, combined) result(out)
        type(arena_t), intent(inout) :: a
        integer,        intent(in)   :: original, base
        integer(int64), intent(in)   :: num, den
        logical,        intent(in)   :: combined
        integer :: out
        integer :: one_arg(1)

        if (.not. combined) then
            out = original
        else if (num == 1_int64 .and. den == 2_int64) then
            one_arg(1) = base
            out = a%func("sqrt", one_arg)
        else
            out = power_node(a, base, num, den)
            if (den == 1_int64 .and. a%kind_of(base) == NK_CONST) then
                if (chars(a%name_of(base)) == "i") then
                    out = simplify_power(a, base, a%int(num))
                end if
            end if
        end if
    end function merged_node

    subroutine integer_power_factor(a, id, base, exponent, yes)
        type(arena_t), intent(in)  :: a
        integer,       intent(in)  :: id
        integer,       intent(out) :: base
        integer(int64), intent(out) :: exponent
        logical,       intent(out) :: yes
        integer(int64) :: den
        logical :: exact

        yes = .false.
        base = id
        exponent = 1_int64
        if (a%kind_of(id) /= NK_POW) return
        call exact_value(a, a%arg_of(id, 2), exponent, den, exact)
        if (.not. exact) return
        if (den /= 1_int64) return
        base = a%arg_of(id, 1)
        yes = .true.
    end subroutine integer_power_factor

    !> u - v with v's terms negated one by one, so that (n + 2) - (n + 1)
    !> folds to 1.
    recursive function shift_between_args(a, u, v) result(d)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: u, v
        integer :: d, k
        integer, allocatable :: terms(:)
        if (a%kind_of(v) == NK_ADD) then
            allocate (terms(a%nargs_of(v) + 1))
            terms(1) = u
            do k = 1, a%nargs_of(v)
                terms(k + 1) = simplify_mul(a, [a%int(-1_int64), a%arg_of(v, k)])
            end do
        else
            terms = [u, simplify_mul(a, [a%int(-1_int64), v])]
        end if
        d = simplify_add(a, terms)
    end function shift_between_args

    logical function gamma_like(a, id)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        gamma_like = .false.
        if (a%kind_of(id) /= NK_FUNC .or. a%nargs_of(id) /= 1) return
        gamma_like = chars(a%name_of(id)) == "gamma" .or. chars(a%name_of(id)) == "factorial"
    end function gamma_like

    !> gamma(w + s)**m gamma(w)**(-m) = (w (w + 1) ... (w + s - 1))**m for an
    !> integer shift 0 < |s| <= 16, with factorial(u) read as gamma(u + 1). The
    !> cancelled pair gets exponent zero and the products are returned in extra.
    recursive subroutine cancel_gamma_ratios(a, bases, exponents, denominators, count, extra)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: bases(:), count
        integer(int64), intent(inout) :: exponents(:)
        integer(int64), intent(in) :: denominators(:)
        integer, allocatable, intent(out) :: extra(:)
        integer :: i, k, shift, low, high, t, difference
        integer :: w(count)
        integer, allocatable :: terms(:)
        logical :: gamma_like(count)
        integer(int64) :: s_num, s_den
        logical :: exact

        allocate (extra(0))
        do i = 1, count
            gamma_like(i) = .false.
            if (exponents(i) == 0_int64 .or. denominators(i) /= 1_int64) cycle
            if (a%kind_of(bases(i)) /= NK_FUNC .or. a%nargs_of(bases(i)) /= 1) cycle
            select case (chars(a%name_of(bases(i))))
            case ("gamma")
                w(i) = a%arg_of(bases(i), 1)
                gamma_like(i) = .true.
            case ("factorial")
                w(i) = simplify_add(a, [a%arg_of(bases(i), 1), a%int(1_int64)])
                gamma_like(i) = .true.
            end select
        end do
        do i = 1, count
            if (.not. gamma_like(i) .or. exponents(i) <= 0_int64) cycle
            do k = 1, count
                if (k == i .or. .not. gamma_like(k)) cycle
                if (exponents(k) /= -exponents(i)) cycle
                difference = shift_between_args(a, w(i), w(k))
                call exact_value(a, difference, s_num, s_den, exact)
                if (.not. exact .or. s_den /= 1_int64) cycle
                if (abs(s_num) > 16_int64) cycle
                if (s_num == 0_int64) then
                    ! gamma(u + 1) and factorial(u): the same function.
                    extra = [extra, a%int(1_int64)]
                    exponents(i) = 0_int64
                    exponents(k) = 0_int64
                    exit
                end if
                shift = int(s_num)
                ! gamma(w_i)/gamma(w_k) with w_i = w_k + shift
                if (shift > 0) then
                    low = w(k)
                    high = shift
                else
                    low = w(i)
                    high = -shift
                end if
                allocate (terms(high))
                do t = 1, high
                    terms(t) = simplify_add(a, [low, a%int(int(t - 1, int64))])
                end do
                if (high > 1) then
                    t = a%mul(terms)
                else
                    t = terms(1)
                end if
                if (shift > 0) then
                    extra = [extra, a%pow(t, a%int(exponents(i)))]
                else
                    extra = [extra, a%pow(t, a%int(-exponents(i)))]
                end if
                deallocate (terms)
                exponents(i) = 0_int64
                exponents(k) = 0_int64
                exit
            end do
        end do
    end subroutine cancel_gamma_ratios

    recursive function simplify_power(a, base, exponent_id) result(out)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: base, exponent_id
        integer                      :: out
        integer, allocatable :: factors(:)
        integer(int64) :: exponent, den, nested, combined, nested_den, nested_g
        integer :: k, normalized_base, pair(2)
        logical :: exact, power_ok, nested_ok

        if (is_nan_id(a, exponent_id)) then
            out = nan_node(a)
            return
        end if

        call exact_value(a, exponent_id, exponent, den, exact)
        if (.not. exact) then
            if (is_nan_id(a, base)) then
                out = nan_node(a)
            else
                out = a%pow(base, exponent_id)
            end if
            return
        end if
        if (exponent == 0_int64) then
            if (is_zero_id(a, base)) then
                out = a%pow(base, exponent_id)
            else
                out = a%int(1_int64)
            end if
            return
        end if
        if (is_nan_id(a, base)) then
            out = nan_node(a)
            return
        end if
        ! exp(u)**n = exp(n*u) for integer n, as SymPy writes it.
        if (den == 1_int64 .and. is_exp_node(a, base)) then
            out = a%func("exp", [simplify_mul(a, [exponent_id, a%arg_of(base, 1)])])
            return
        end if
        call simplify_domain_power(a, base, exponent, den, out, power_ok)
        if (power_ok) return
        if (den /= 1_int64) then
            ! 24**(1/3) = 2*3**(1/3), (16/5)**(1/2) = 4*5**(1/2)/5
            call extract_radical(a, base, exponent, den, .false., out, power_ok)
            if (power_ok) return
            out = a%pow(base, exponent_id)
            return
        end if
        ! 1/(a + b*sqrt(c)) = (a - b*sqrt(c))/(a**2 - b**2*c) for exact a, b, c,
        ! and 1/sqrt(c) = sqrt(c)/c
        if (exponent == -1_int64) then
            call rationalised(a, base, out, power_ok)
            if (power_ok) return
            if (is_sqrt_node(a, base)) then
                call extract_radical(a, a%arg_of(base, 1), -1_int64, 2_int64, .true., &
                    out, power_ok)
                if (power_ok) return
            end if
        end if
        if (exponent == 1_int64) then
            out = base
            return
        end if
        if (exponent == 2_int64 .and. a%kind_of(base) == NK_FUNC) then
            if (chars(a%name_of(base)) == "sqrt") then
                if (a%nargs_of(base) == 1) then
                    out = a%arg_of(base, 1)
                    return
                end if
            end if
        end if
        if (is_one_id(a, base)) then
            out = a%int(1_int64)
            return
        end if
        if (is_zero_id(a, base)) then
            if (exponent > 0_int64) then
                out = a%int(0_int64)
            else
                out = a%pow(base, exponent_id)
            end if
            return
        end if

        if (a%kind_of(base) == NK_CONST) then
            if (chars(a%name_of(base)) == "i") then
                select case (modulo(exponent, 4_int64))
                case (0_int64)
                    out = a%int(1_int64)
                case (1_int64)
                    out = base
                case (2_int64)
                    out = a%int(-1_int64)
                case default
                    pair(1) = a%int(-1_int64)
                    pair(2) = base
                    out = simplify_mul(a, pair)
                end select
                return
            end if
        end if

        if (is_exact_scalar_kind(a%kind_of(base))) then
            out = exact_pow_node(a, base, exponent, power_ok)
            if (power_ok) then
                return
            end if
        end if

        ! A common scalar in a denominator is the one place where Wolfram's
        ! FullSimplify consistently exposes a useful canonical form. Keep
        ! this local to negative powers: factoring every sum would alter the
        ! structural spelling of ordinary polynomial results and can hide
        ! like-term cancellation from downstream coefficient extraction.
        if (exponent < 0_int64 .and. a%kind_of(base) == NK_ADD) then
            normalized_base = factor_common_add_node(a, base)
            if (normalized_base /= base) then
                out = simplify_power(a, normalized_base, exponent_id)
                return
            end if
        end if

        if (a%kind_of(base) == NK_MUL) then
            allocate (factors(a%nargs_of(base)))
            do k = 1, size(factors)
                factors(k) = simplify_power(a, a%arg_of(base, k), exponent_id)
            end do
            out = simplify_mul(a, factors)
            return
        end if

        ! (z**(p/q))**n = z**(p*n/q) for integer n. An odd power of sqrt(z)
        ! keeps its spelling.
        call rational_power_factor(a, base, out, nested, nested_den, nested_ok)
        if (nested_ok .and. is_sqrt_node(a, base)) then
            nested_ok = mod(exponent, 2_int64) == 0_int64
        end if
        if (nested_ok) then
            call checked_mul(nested, exponent, combined, exact)
            if (exact) then
                nested_g = gcd_i64(abs(combined), nested_den)
                out = merged_node(a, base, out, combined/nested_g, &
                    nested_den/nested_g, .true.)
                return
            end if
        end if
        out = a%pow(base, exponent_id)
    end function simplify_power

    recursive function simplify_function(a, name, args) result(out)
        type(arena_t), intent(inout) :: a
        character(*),  intent(in)    :: name
        integer,       intent(in)    :: args(:)
        integer                      :: out
        integer(int64) :: order, den
        integer(int64) :: periodic_numerator, periodic_denominator
        integer(int64) :: factorial
        logical :: exact
        logical :: factorial_ok
        logical :: trig_constant_ok
        logical :: periodic_ok
        logical :: negated_argument, odd_head, even_head
        integer :: trig_constant
        integer :: periodic_constant
        integer :: positive_argument
        integer :: bessel_args(2), pair(2), one_arg(1)
        integer :: integer_sign
        logical :: domain_applied, integer_ok

        if (nan_propagates_function(name, a, args)) then
            out = nan_node(a)
            return
        end if
        call simplify_domain_function(a, name, args, out, domain_applied)
        if (domain_applied) return

        out = a%func(name, args)
        if (size(args) == 0) return

        trig_constant_ok = .false.
        select case (name)
        case ("asin", "acos", "atan", "asinh", "acosh", "atanh")
            call exact_inverse_value(a, name, args(1), trig_constant, &
                trig_constant_ok)
        end select
        if (trig_constant_ok) then
            out = trig_constant
            return
        end if

        odd_head = .false.
        even_head = .false.
        select case (name)
        case ("sin", "tan", "sinh", "tanh", "csc", "cot", "csch", &
                "coth", "asin", "atan", "asinh", "atanh")
            odd_head = .true.
        case ("cos", "cosh", "sec", "sech", "abs")
            even_head = .true.
        end select
        negated_argument = .false.
        if (odd_head .or. even_head) then
            call split_negated_argument(a, args(1), positive_argument, &
                negated_argument)
        end if
        if (negated_argument .and. (odd_head .or. even_head)) then
            one_arg(1) = positive_argument
            if (odd_head) then
                pair(1) = a%int(-1_int64)
                pair(2) = a%func(name, one_arg)
                out = simplify_mul(a, pair)
            else
                out = a%func(name, one_arg)
            end if
            return
        end if

        select case (name)
        case ("Piecewise")
            out = simplify_piecewise(a, args)
        case ("If")
            call simplify_if(a, args, out)
        case ("Boole")
            call simplify_boole(a, args, out)
        case ("Less", "LessEqual", "Greater", "GreaterEqual", "Equal", &
                "Unequal")
            call simplify_condition(a, name, args, out)
        case ("sin", "tan", "sinh", "tanh", "asin", "atan", "asinh")
            if (is_zero_id(a, args(1))) out = a%int(0_int64)
            if (name == "sin" .or. name == "tan") then
                call exact_trig_value(a, name, args(1), trig_constant, &
                    trig_constant_ok)
                if (trig_constant_ok) out = trig_constant
            end if
        case ("cos", "cosh", "exp")
            if (is_zero_id(a, args(1))) out = a%int(1_int64)
            if (name == "cos") then
                call exact_trig_value(a, name, args(1), trig_constant, &
                    trig_constant_ok)
                if (trig_constant_ok) out = trig_constant
            else if (name == "exp") then
                call exact_value(a, args(1), order, den, exact)
                if (exact) then
                    out = simplify_power(a, a%const("e"), args(1))
                else
                    call rational_i_pi_multiple(a, args(1), &
                        periodic_numerator, periodic_denominator, periodic_ok)
                    if (periodic_ok) then
                        periodic_constant = exact_periodic_constant(a, &
                            periodic_numerator, periodic_denominator, &
                            periodic_ok)
                        if (periodic_ok) out = periodic_constant
                    end if
                    ! exp(log(c)) = c for every nonzero c; an exact number
                    ! shows that it is nonzero.
                    if (a%kind_of(args(1)) == NK_FUNC .and. a%nargs_of(args(1)) == 1) then
                        if (chars(a%name_of(args(1))) == "log") then
                            call exact_value(a, a%arg_of(args(1), 1), order, den, exact)
                            if (exact .and. order /= 0_int64) out = a%arg_of(args(1), 1)
                        end if
                    end if
                end if
            end if
        case ("log")
            call exact_log_value(a, args(1), trig_constant, trig_constant_ok)
            if (trig_constant_ok) out = trig_constant
        case ("log10")
            call exact_log10_value(a, args(1), trig_constant, trig_constant_ok)
            if (trig_constant_ok) out = trig_constant
        case ("min", "max", "Min", "Max")
            call exact_extremum_value(a, name, args, trig_constant, &
                trig_constant_ok)
            if (trig_constant_ok) out = trig_constant
        case ("atan2")
            call exact_atan2_value(a, args, trig_constant, trig_constant_ok)
            if (trig_constant_ok) out = trig_constant
        case ("sign")
            call exact_sign_value(a, args(1), trig_constant, trig_constant_ok)
            if (trig_constant_ok) out = trig_constant
        case ("floor", "ceiling")
            call exact_rounding_value(a, name, args(1), trig_constant, &
                trig_constant_ok)
            if (trig_constant_ok) out = trig_constant
        case ("csc", "sec", "cot")
            call exact_reciprocal_trig_value(a, name, args(1), trig_constant, &
                trig_constant_ok)
            if (trig_constant_ok) out = trig_constant
        case ("sech")
            if (is_zero_id(a, args(1))) out = a%int(1_int64)
        case ("sqrt", "abs")
            if (is_zero_id(a, args(1))) out = a%int(0_int64)
            if (is_one_id(a, args(1))) out = a%int(1_int64)
            if (name == "sqrt") then
                call exact_square_root(a, args(1), trig_constant, &
                    trig_constant_ok)
                if (trig_constant_ok) then
                    out = trig_constant
                else
                    ! sqrt(8) = 2*sqrt(2), sqrt(16/5) = 4*sqrt(5)/5
                    call extract_radical(a, args(1), 1_int64, 2_int64, .true., &
                        trig_constant, trig_constant_ok)
                    if (trig_constant_ok) out = trig_constant
                end if
            else
                call exact_absolute_value(a, args(1), trig_constant, &
                    trig_constant_ok)
                if (trig_constant_ok) out = trig_constant
                if (a%kind_of(args(1)) == NK_FUNC) then
                    if (a%nargs_of(args(1)) == 1) then
                        if (chars(a%name_of(args(1))) == "abs") then
                            out = args(1)
                        end if
                    end if
                end if
            end if
        case ("Si", "erfi", "li")
            ! Si(0) = erfi(0) = li(0) = 0
            if (is_zero_id(a, args(1))) out = a%int(0_int64)
        case ("zeta")
            call exact_zeta_value(a, args(1), trig_constant, trig_constant_ok)
            if (trig_constant_ok) out = trig_constant
        case ("polylog")
            if (size(args) == 2) then
                call exact_polylog_value(a, args, trig_constant, trig_constant_ok)
                if (trig_constant_ok) out = trig_constant
            end if
        case ("LambertW")
            ! W(0) = 0, W(e) = 1, W(-1/e) = -1
            if (is_zero_id(a, args(1))) out = a%int(0_int64)
            if (a%kind_of(args(1)) == NK_CONST) then
                if (chars(a%name_of(args(1))) == "e") out = a%int(1_int64)
            end if
            if (args(1) == simplify_mul(a, [a%int(-1_int64), &
                a%pow(a%const("e"), a%int(-1_int64))])) out = a%int(-1_int64)
        case ("erf", "erfc")
            if (is_zero_id(a, args(1))) then
                if (name == "erf") then
                    out = a%int(0_int64)
                else
                    out = a%int(1_int64)
                end if
            end if
        case ("gamma")
            call exact_integer_sign(a, args(1), integer_sign, integer_ok)
            if (integer_ok) then
                if (integer_sign <= 0) then
                    out = a%const("zoo")
                    return
                end if
            end if
            call exact_value(a, args(1), order, den, exact)
            if (exact) then
                if (den == 1_int64 .and. order >= 1_int64 .and. &
                    order <= 21_int64) then
                    call factorial_i64(int(order - 1_int64), factorial, &
                        factorial_ok)
                    if (factorial_ok) out = a%int(factorial)
                else if (den == 2_int64) then
                    call half_integer_gamma(a, order, out)
                end if
            end if
        case ("factorial")
            call exact_integer_sign(a, args(1), integer_sign, integer_ok)
            if (integer_ok) then
                if (integer_sign < 0) then
                    out = a%const("zoo")
                    return
                end if
                call exact_factorial_value(a, args(1), out, exact)
                if (exact) return
            end if
        case ("loggamma")
            call exact_integer_sign(a, args(1), integer_sign, integer_ok)
            if (integer_ok) then
                if (integer_sign <= 0) then
                    out = a%const("oo")
                    return
                end if
            end if
            call exact_loggamma_value(a, args(1), out, exact)
        case ("legendrep")
            call exact_legendre_value(a, args, out, exact)
        case ("elliptic_k", "elliptic_e")
            ! K(0) = E(0) = pi/2 and E(1) = 1 (DLMF 19.6.1); K(1) diverges
            ! and stays applied.
            if (is_zero_id(a, args(1))) then
                pair(1) = a%rat(1_int64, 2_int64)
                pair(2) = a%const("pi")
                out = simplify_mul(a, pair)
            else if (name == "elliptic_e" .and. is_one_id(a, args(1))) then
                out = a%int(1_int64)
            end if
        case ("besselj")
            if (size(args) < 2) return
            call exact_value(a, args(1), order, den, exact)
            if (.not. exact) return
            if (den /= 1_int64) return
            if (order >= 0_int64 .and. is_zero_id(a, args(2))) then
                if (order == 0_int64) then
                    out = a%int(1_int64)
                else
                    out = a%int(0_int64)
                end if
                return
            end if
            if (order >= 0_int64) return
            if (order == MIN_I64) return
            bessel_args(1) = a%int(-order)
            bessel_args(2) = args(2)
            out = a%func("besselj", bessel_args)
            if (mod(-order, 2_int64) == 1_int64) then
                pair(1) = a%int(-1_int64)
                pair(2) = out
                out = a%mul(pair)
            end if
        case ("besseli")
            if (size(args) < 2) return
            call exact_value(a, args(1), order, den, exact)
            if (.not. exact .or. den /= 1_int64 .or. order < 0_int64) return
            if (is_zero_id(a, args(2))) then
                if (order == 0_int64) then
                    out = a%int(1_int64)
                else
                    out = a%int(0_int64)
                end if
            end if
        end select
    end function simplify_function

    function simplify_piecewise(a, args) result(out)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: args(:)
        integer :: out
        integer, allocatable :: kept(:), output(:)
        integer :: branches_id, pair_id, k, nkept, default_id
        logical :: decided, truth, have_unknown

        out = a%func("Piecewise", args)
        if (size(args) < 1) return
        branches_id = args(1)
        if (a%kind_of(branches_id) /= NK_FUNC) return
        if (chars(a%name_of(branches_id)) /= "List") return

        allocate (kept(a%nargs_of(branches_id)))
        nkept = 0
        have_unknown = .false.
        do k = 1, a%nargs_of(branches_id)
            pair_id = a%arg_of(branches_id, k)
            if (a%kind_of(pair_id) /= NK_FUNC) return
            if (chars(a%name_of(pair_id)) /= "List") return
            if (a%nargs_of(pair_id) /= 2) return
            call simplify_condition_value(a, a%arg_of(pair_id, 2), decided, truth)
            if (decided) then
                if (truth) then
                    if (.not. have_unknown) then
                        out = a%arg_of(pair_id, 1)
                        return
                    end if
                    nkept = nkept + 1
                    kept(nkept) = pair_id
                    exit
                end if
                cycle
            end if
            have_unknown = .true.
            nkept = nkept + 1
            kept(nkept) = pair_id
        end do

        if (.not. have_unknown) then
            if (size(args) >= 2) then
                out = args(2)
            else
                out = a%int(0_int64)
            end if
            return
        end if

        if (size(args) >= 2) then
            default_id = args(2)
        else
            default_id = a%int(0_int64)
        end if
        allocate (output(2))
        output(1) = a%func("List", kept(1:nkept))
        output(2) = default_id
        out = a%func("Piecewise", output)
    end function simplify_piecewise

    subroutine simplify_if(a, args, out)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: args(:)
        integer, intent(out) :: out
        logical :: decided, truth

        out = a%func("If", args)
        if (size(args) /= 3) return
        call simplify_condition_value(a, args(1), decided, truth)
        if (.not. decided) return
        if (truth) then
            out = args(2)
        else
            out = args(3)
        end if
    end subroutine simplify_if

    subroutine simplify_boole(a, args, out)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: args(:)
        integer, intent(out) :: out
        logical :: decided, truth

        out = a%func("Boole", args)
        if (size(args) /= 1) return
        call simplify_condition_value(a, args(1), decided, truth)
        if (.not. decided) return
        if (truth) then
            out = a%int(1_int64)
        else
            out = a%int(0_int64)
        end if
    end subroutine simplify_boole

    subroutine simplify_condition(a, name, args, out)
        type(arena_t), intent(inout) :: a
        character(*), intent(in) :: name
        integer, intent(in) :: args(:)
        integer, intent(out) :: out
        logical :: decided, truth

        out = a%func(name, args)
        if (size(args) /= 2) return
        call simplify_condition_value(a, a%func(name, args), decided, truth)
        if (.not. decided) return
        if (truth) then
            out = a%sym("True")
        else
            out = a%sym("False")
        end if
    end subroutine simplify_condition

    subroutine simplify_condition_value(a, id, decided, truth)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        logical, intent(out) :: decided, truth
        character(:), allocatable :: name
        integer(int64) :: n1, d1, n2, d2, left, right
        logical :: exact1, exact2, product_ok

        decided = .false.
        truth = .false.
        if (a%kind_of(id) == NK_SYM) then
            name = chars(a%name_of(id))
            if (name == "True") then
                decided = .true.
                truth = .true.
            else if (name == "False") then
                decided = .true.
            end if
            return
        end if
        if (a%kind_of(id) /= NK_FUNC) return
        name = chars(a%name_of(id))
        if (a%nargs_of(id) /= 2) return
        call exact_value(a, a%arg_of(id, 1), n1, d1, exact1)
        if (.not. exact1) return
        call exact_value(a, a%arg_of(id, 2), n2, d2, exact2)
        if (.not. exact2) return
        call checked_mul(n1, d2, left, product_ok)
        if (.not. product_ok) return
        call checked_mul(n2, d1, right, product_ok)
        if (.not. product_ok) return
        select case (name)
        case ("Less")
            truth = left < right
        case ("LessEqual")
            truth = left <= right
        case ("Greater")
            truth = left > right
        case ("GreaterEqual")
            truth = left >= right
        case ("Equal")
            truth = left == right
        case ("Unequal")
            truth = left /= right
        case default
            return
        end select
        decided = .true.
    end subroutine simplify_condition_value

    subroutine exact_trig_value(a, name, id, out, ok)
        type(arena_t), intent(inout) :: a
        character(*), intent(in) :: name
        integer, intent(in) :: id
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer(int64) :: numerator, denominator
        integer :: sine, cosine
        logical :: parts_ok

        out = id
        ok = .false.
        if (name /= "sin" .and. name /= "cos" .and. name /= "tan") return
        call rational_pi_multiple(a, id, numerator, denominator, parts_ok)
        if (.not. parts_ok) return
        call exact_sine_cosine(a, numerator, denominator, sine, cosine, &
            parts_ok)
        if (.not. parts_ok) return

        select case (name)
        case ("sin")
            out = sine
        case ("cos")
            out = cosine
        case ("tan")
            if (is_zero_id(a, cosine)) return
            out = simplify_mul(a, [sine, simplify_power(a, cosine, a%int(-1_int64))])
        end select
        ok = .true.
    end subroutine exact_trig_value

    subroutine exact_reciprocal_trig_value(a, name, id, out, ok)
        type(arena_t), intent(inout) :: a
        character(*), intent(in) :: name
        integer, intent(in) :: id
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer :: sine, cosine
        logical :: sine_ok, cosine_ok

        out = id
        ok = .false.
        call exact_trig_value(a, "sin", id, sine, sine_ok)
        call exact_trig_value(a, "cos", id, cosine, cosine_ok)
        if (.not. sine_ok .or. .not. cosine_ok) return

        select case (name)
        case ("csc")
            if (is_zero_id(a, sine)) return
            out = simplify_power(a, sine, a%int(-1_int64))
        case ("sec")
            if (is_zero_id(a, cosine)) return
            out = simplify_power(a, cosine, a%int(-1_int64))
        case ("cot")
            if (is_zero_id(a, sine)) return
            if (sine == cosine) then
                out = a%int(1_int64)
            else
                out = mul_pair(a, cosine, &
                    simplify_power(a, sine, a%int(-1_int64)))
            end if
        case default
            return
        end select
        ok = .true.
    end subroutine exact_reciprocal_trig_value

    subroutine exact_inverse_value(a, name, id, out, ok)
        type(arena_t), intent(inout) :: a
        character(*), intent(in) :: name
        integer, intent(in) :: id
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer :: half_pi, quarter_pi, imaginary_half_pi, imaginary_log

        out = id
        ok = .false.
        half_pi = mul_pair(a, a%rat(1_int64, 2_int64), a%const("pi"))
        quarter_pi = mul_pair(a, a%rat(1_int64, 4_int64), a%const("pi"))

        select case (name)
        case ("asin")
            if (is_zero_id(a, id)) then
                out = a%int(0_int64)
            else if (is_one_id(a, id)) then
                out = half_pi
            else if (is_minus_one_id(a, id)) then
                out = mul_pair(a, a%int(-1_int64), half_pi)
            else
                call exact_inverse_trig_special_value(a, "asin", id, out, ok)
                if (ok) return
                call exact_odd_imaginary_log_value(a, id, out, ok)
                if (.not. ok) return
            end if
        case ("acos")
            if (is_one_id(a, id)) then
                out = a%int(0_int64)
            else if (is_zero_id(a, id)) then
                out = half_pi
            else if (is_minus_one_id(a, id)) then
                out = a%const("pi")
            else
                call exact_inverse_trig_special_value(a, "acos", id, out, ok)
                if (ok) return
                call exact_odd_imaginary_log_value(a, id, imaginary_log, ok)
                if (.not. ok) return
                out = add_pair(a, half_pi, mul_pair(a, &
                    a%int(-1_int64), imaginary_log))
            end if
        case ("atan")
            if (is_zero_id(a, id)) then
                out = a%int(0_int64)
            else if (is_one_id(a, id)) then
                out = quarter_pi
            else if (is_minus_one_id(a, id)) then
                out = mul_pair(a, a%int(-1_int64), quarter_pi)
            else
                call exact_inverse_trig_special_value(a, "atan", id, out, ok)
                if (ok) return
                call exact_odd_imaginary_value(a, id, a%const("oo"), out, ok)
                if (.not. ok) return
            end if
        case ("asinh")
            if (is_zero_id(a, id)) then
                out = a%int(0_int64)
            else
                call exact_odd_real_log_value(a, id, out, ok)
                if (ok) return
                call exact_odd_imaginary_value(a, id, half_pi, out, ok)
                if (.not. ok) return
            end if
        case ("acosh")
            if (is_one_id(a, id)) then
                out = a%int(0_int64)
            else if (is_zero_id(a, id)) then
                imaginary_half_pi = mul_pair(a, a%const("i"), half_pi)
                out = imaginary_half_pi
            else if (is_minus_one_id(a, id)) then
                out = mul_pair(a, a%const("i"), a%const("pi"))
            else
                call exact_acosh_imaginary_value(a, id, out, ok)
                if (.not. ok) return
            end if
        case ("atanh")
            if (is_zero_id(a, id)) then
                out = a%int(0_int64)
            else if (is_one_id(a, id)) then
                out = a%const("oo")
            else if (is_minus_one_id(a, id)) then
                out = mul_pair(a, a%int(-1_int64), a%const("oo"))
            else
                call exact_odd_imaginary_value(a, id, quarter_pi, out, ok)
                if (.not. ok) return
            end if
        case default
            return
        end select
        ok = .true.
    end subroutine exact_inverse_value

    subroutine exact_inverse_trig_special_value(a, name, id, out, ok)
        type(arena_t), intent(inout) :: a
        character(*), intent(in) :: name
        integer, intent(in) :: id
        integer, intent(out) :: out
        logical, intent(out) :: ok

        out = id
        ok = .false.
        select case (name)
        case ("asin")
            call exact_inverse_trig_candidate(a, "sin", id, 1_int64, 6_int64, &
                out, ok)
            if (ok) return
            call exact_inverse_trig_candidate(a, "sin", id, -1_int64, 6_int64, &
                out, ok)
            if (ok) return
            call exact_inverse_trig_candidate(a, "sin", id, 1_int64, 4_int64, &
                out, ok)
            if (ok) return
            call exact_inverse_trig_candidate(a, "sin", id, -1_int64, 4_int64, &
                out, ok)
            if (ok) return
            call exact_inverse_trig_candidate(a, "sin", id, 1_int64, 3_int64, &
                out, ok)
            if (ok) return
            call exact_inverse_trig_candidate(a, "sin", id, -1_int64, 3_int64, &
                out, ok)
        case ("acos")
            call exact_inverse_trig_candidate(a, "cos", id, 1_int64, 6_int64, &
                out, ok)
            if (ok) return
            call exact_inverse_trig_candidate(a, "cos", id, 1_int64, 4_int64, &
                out, ok)
            if (ok) return
            call exact_inverse_trig_candidate(a, "cos", id, 1_int64, 3_int64, &
                out, ok)
            if (ok) return
            call exact_inverse_trig_candidate(a, "cos", id, 2_int64, 3_int64, &
                out, ok)
            if (ok) return
            call exact_inverse_trig_candidate(a, "cos", id, 3_int64, 4_int64, &
                out, ok)
            if (ok) return
            call exact_inverse_trig_candidate(a, "cos", id, 5_int64, 6_int64, &
                out, ok)
        case ("atan")
            call exact_inverse_trig_candidate(a, "tan", id, 1_int64, 6_int64, &
                out, ok)
            if (ok) return
            call exact_inverse_trig_candidate(a, "tan", id, -1_int64, 6_int64, &
                out, ok)
            if (ok) return
            call exact_inverse_trig_candidate(a, "tan", id, 1_int64, 3_int64, &
                out, ok)
            if (ok) return
            call exact_inverse_trig_candidate(a, "tan", id, -1_int64, 3_int64, &
                out, ok)
        end select
    end subroutine exact_inverse_trig_special_value

    subroutine exact_inverse_trig_candidate(a, name, id, numerator, denominator, &
            out, ok)
        type(arena_t), intent(inout) :: a
        character(*), intent(in) :: name
        integer, intent(in) :: id
        integer(int64), intent(in) :: numerator, denominator
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer :: angle, expected, alternate, root_two, one_arg(1)
        logical :: expected_ok

        out = id
        ok = .false.
        angle = mul_pair(a, a%rat(numerator, denominator), a%const("pi"))
        call exact_trig_value(a, name, angle, expected, expected_ok)
        if (.not. expected_ok) return
        if (id == expected) then
            out = angle
            ok = .true.
            return
        end if
        if (denominator /= 4_int64) return
        one_arg(1) = a%int(2_int64)
        root_two = a%func("sqrt", one_arg)
        alternate = mul_pair(a, root_two, a%rat(1_int64, 2_int64))
        if (name == "sin" .and. numerator < 0_int64) then
            alternate = mul_pair(a, a%int(-1_int64), alternate)
        else if (name == "cos" .and. &
                (modulo(numerator, 8_int64) == 3_int64 .or. &
                modulo(numerator, 8_int64) == 5_int64)) then
            alternate = mul_pair(a, a%int(-1_int64), alternate)
        end if
        if (id /= alternate) return
        out = angle
        ok = .true.
    end subroutine exact_inverse_trig_candidate

    subroutine exact_acosh_imaginary_value(a, id, out, ok)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: id
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer :: magnitude, half_pi, imaginary_half_pi
        logical :: negated, magnitude_ok

        out = id
        ok = .false.
        call exact_imaginary_argument(a, id, negated, ok)
        if (.not. ok) return
        call exact_log_one_plus_sqrt_two(a, magnitude, magnitude_ok)
        if (.not. magnitude_ok) return
        half_pi = mul_pair(a, a%rat(1_int64, 2_int64), a%const("pi"))
        call signed_imaginary_value(a, half_pi, negated, imaginary_half_pi)
        out = add_pair(a, magnitude, imaginary_half_pi)
        ok = .true.
    end subroutine exact_acosh_imaginary_value

    subroutine exact_log_one_plus_sqrt_two(a, out, ok)
        type(arena_t), intent(inout) :: a
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer :: one_arg(1), root_two, one_plus_root_two

        out = a%int(0_int64)
        ok = .false.
        one_arg(1) = a%int(2_int64)
        root_two = a%func("sqrt", one_arg)
        one_plus_root_two = add_pair(a, a%int(1_int64), root_two)
        one_arg(1) = one_plus_root_two
        out = a%func("log", one_arg)
        ok = .true.
    end subroutine exact_log_one_plus_sqrt_two

    subroutine exact_imaginary_argument(a, id, negated, ok)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        logical, intent(out) :: negated, ok
        integer :: positive

        negated = .false.
        ok = .false.
        call split_negated_argument(a, id, positive, negated)
        if (a%kind_of(positive) /= NK_CONST) return
        if (chars(a%name_of(positive)) /= "i") return
        ok = .true.
    end subroutine exact_imaginary_argument

    subroutine exact_odd_imaginary_value(a, id, angle, out, ok)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: id, angle
        integer, intent(out) :: out
        logical, intent(out) :: ok
        logical :: negated

        out = id
        ok = .false.
        call exact_imaginary_argument(a, id, negated, ok)
        if (.not. ok) return
        call signed_imaginary_value(a, angle, negated, out)
        ok = .true.
    end subroutine exact_odd_imaginary_value

    subroutine exact_odd_imaginary_log_value(a, id, out, ok)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: id
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer :: magnitude
        logical :: negated, magnitude_ok

        out = id
        ok = .false.
        call exact_imaginary_argument(a, id, negated, ok)
        if (.not. ok) return
        call exact_log_one_plus_sqrt_two(a, magnitude, magnitude_ok)
        if (.not. magnitude_ok) return
        call signed_imaginary_value(a, magnitude, negated, out)
        ok = .true.
    end subroutine exact_odd_imaginary_log_value

    subroutine exact_odd_real_log_value(a, id, out, ok)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: id
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer :: positive, magnitude
        logical :: negated, magnitude_ok

        out = id
        ok = .false.
        if (is_minus_one_id(a, id)) then
            positive = a%int(1_int64)
            negated = .true.
        else
            call split_negated_argument(a, id, positive, negated)
        end if
        if (.not. is_one_id(a, positive)) return
        call exact_log_one_plus_sqrt_two(a, magnitude, magnitude_ok)
        if (.not. magnitude_ok) return
        out = magnitude
        if (negated) out = mul_pair(a, a%int(-1_int64), out)
        ok = .true.
    end subroutine exact_odd_real_log_value

    subroutine signed_imaginary_value(a, value, negated, out)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: value
        logical, intent(in) :: negated
        integer, intent(out) :: out

        out = mul_pair(a, a%const("i"), value)
        if (negated) out = mul_pair(a, a%int(-1_int64), out)
    end subroutine signed_imaginary_value

    subroutine exact_log_value(a, id, out, ok)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: id
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer :: half_pi, positive, positive_log, imaginary_pi, one_arg(1)
        logical :: negated
        integer(int64) :: numerator, denominator
        logical :: exact

        out = id
        ok = .false.
        if (is_zero_id(a, id)) then
            out = a%const("zoo")
            ok = .true.
            return
        end if
        if (is_one_id(a, id)) then
            out = a%int(0_int64)
            ok = .true.
            return
        end if
        if (a%kind_of(id) == NK_CONST) then
            if (chars(a%name_of(id)) == "e") then
                out = a%int(1_int64)
                ok = .true.
                return
            else if (chars(a%name_of(id)) == "i") then
                half_pi = mul_pair(a, a%rat(1_int64, 2_int64), &
                    a%const("pi"))
                out = mul_pair(a, a%const("i"), half_pi)
                ok = .true.
                return
            end if
        end if
        if (a%kind_of(id) == NK_POW) then
            if (a%nargs_of(id) == 2) then
                if (a%kind_of(a%arg_of(id, 1)) == NK_CONST) then
                    if (chars(a%name_of(a%arg_of(id, 1))) == "e") then
                        call exact_value(a, a%arg_of(id, 2), numerator, &
                            denominator, exact)
                        if (exact) then
                            out = a%arg_of(id, 2)
                            ok = .true.
                            return
                        end if
                    end if
                end if
            end if
        end if
        call exact_value(a, id, numerator, denominator, exact)
        if (exact .and. numerator < 0_int64) then
            if (numerator == MIN_I64) return
            if (denominator == 1_int64) then
                positive = a%int(-numerator)
            else
                positive = a%rat(-numerator, denominator)
            end if
            if (is_one_id(a, positive)) then
                positive_log = a%int(0_int64)
            else
                one_arg(1) = positive
                positive_log = a%func("log", one_arg)
            end if
            imaginary_pi = mul_pair(a, a%const("i"), a%const("pi"))
            out = add_pair(a, positive_log, imaginary_pi)
            ok = .true.
            return
        end if
        call split_negated_argument(a, id, positive, negated)
        if (negated) then
            if (a%kind_of(positive) == NK_CONST) then
                if (chars(a%name_of(positive)) == "i") then
                    half_pi = mul_pair(a, a%rat(1_int64, 2_int64), &
                        a%const("pi"))
                    out = mul_pair(a, a%int(-1_int64), &
                        mul_pair(a, a%const("i"), half_pi))
                    ok = .true.
                end if
            end if
        end if
    end subroutine exact_log_value

    subroutine exact_log10_value(a, id, out, ok)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: id
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer(int64) :: numerator, denominator
        integer(int64) :: numerator_power, denominator_power
        logical :: exact, numerator_ok, denominator_ok
        integer :: one_arg(1)

        one_arg(1) = id
        out = a%func("log10", one_arg)
        ok = .false.
        call exact_value(a, id, numerator, denominator, exact)
        if (.not. exact) return
        call power_of_ten_exponent(numerator, numerator_power, numerator_ok)
        if (.not. numerator_ok) return
        call power_of_ten_exponent(denominator, denominator_power, &
            denominator_ok)
        if (.not. denominator_ok) return
        out = a%int(numerator_power - denominator_power)
        ok = .true.
    end subroutine exact_log10_value

    subroutine power_of_ten_exponent(value, exponent, ok)
        integer(int64), intent(in) :: value
        integer(int64), intent(out) :: exponent
        logical, intent(out) :: ok
        integer(int64) :: remaining

        remaining = value
        exponent = 0_int64
        ok = .false.
        if (remaining < 1_int64) return
        do while (remaining > 1_int64)
            if (modulo(remaining, 10_int64) /= 0_int64) return
            remaining = remaining/10_int64
            exponent = exponent + 1_int64
        end do
        ok = .true.
    end subroutine power_of_ten_exponent

    subroutine exact_extremum_value(a, name, args, out, ok)
        type(arena_t), intent(inout) :: a
        character(*), intent(in) :: name
        integer, intent(in) :: args(:)
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer :: best, k
        integer(int64) :: best_numerator, best_denominator
        integer(int64) :: numerator, denominator, left, right
        logical :: best_exact, exact, compare_ok, is_minimum

        out = a%func(name, args)
        ok = .false.
        if (size(args) < 2) return
        call exact_value(a, args(1), best_numerator, best_denominator, &
            best_exact)
        if (.not. best_exact) return
        best = args(1)
        is_minimum = name == "min" .or. name == "Min"
        do k = 2, size(args)
            call exact_value(a, args(k), numerator, denominator, exact)
            if (.not. exact) return
            call checked_mul(best_numerator, denominator, left, compare_ok)
            if (.not. compare_ok) return
            call checked_mul(numerator, best_denominator, right, compare_ok)
            if (.not. compare_ok) return
            if (is_minimum) then
                if (right < left) then
                    best = args(k)
                    best_numerator = numerator
                    best_denominator = denominator
                end if
            else
                if (right > left) then
                    best = args(k)
                    best_numerator = numerator
                    best_denominator = denominator
                end if
            end if
        end do
        out = best
        ok = .true.
    end subroutine exact_extremum_value

    subroutine exact_legendre_value(a, args, out, ok)
        type(arena_t), intent(inout) :: a
        integer, intent(in)           :: args(:)
        integer, intent(out)          :: out
        logical, intent(out)          :: ok
        integer(int64) :: degree, order, den
        integer(int64) :: denominator, next_denominator
        integer(int64) :: left_choice, right_choice, numerator
        integer(int64) :: product
        integer :: m, power
        integer :: coefficient, power_id, term, result
        logical :: exact, coefficient_ok

        out = a%func("legendrep", args)
        ok = .false.
        if (size(args) /= 3) return

        call exact_value(a, args(1), degree, den, exact)
        if (.not. exact .or. den /= 1_int64) return
        if (degree < 0_int64 .or. degree > MAX_NATIVE_LEGENDRE_DEGREE) return
        call exact_value(a, args(2), order, den, exact)
        if (.not. exact .or. den /= 1_int64 .or. order /= 0_int64) return

        if (degree == 0_int64) then
            out = a%int(1_int64)
            ok = .true.
            return
        end if

        denominator = 1_int64
        do m = 1, int(degree)
            call checked_mul(denominator, 2_int64, next_denominator, &
                coefficient_ok)
            if (.not. coefficient_ok) return
            denominator = next_denominator
        end do

        result = a%int(0_int64)
        do m = 0, int(degree/2_int64)
            call binomial_nonnegative(degree, int(m, int64), left_choice, &
                coefficient_ok)
            if (.not. coefficient_ok) return
            call binomial_nonnegative(2_int64*degree - 2_int64*int(m, int64), &
                degree, right_choice, coefficient_ok)
            if (.not. coefficient_ok) return
            call checked_mul(left_choice, right_choice, product, coefficient_ok)
            if (.not. coefficient_ok) return
            if (mod(m, 2) == 1) product = -product
            numerator = product
            coefficient = a%rat(numerator, denominator)
            power = int(degree - 2_int64*int(m, int64))
            if (power == 0) then
                power_id = a%int(1_int64)
            else
                power_id = simplify_power(a, args(3), a%int(int(power, int64)))
            end if
            term = mul_pair(a, coefficient, power_id)
            if (m == 0) then
                result = term
            else
                result = add_pair(a, result, term)
            end if
        end do
        out = result
        ok = .true.
    end subroutine exact_legendre_value

    subroutine exact_loggamma_value(a, id, out, ok)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: id
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer(int64) :: order, denominator
        integer(int64) :: factorial_value, factorial_n
        integer(int64) :: four_power, next_value
        integer(int64) :: coefficient_denominator
        logical :: exact, factorial_ok, product_ok
        integer :: n, k, one_arg(1)
        integer :: coefficient, square_root_pi, gamma_value

        one_arg(1) = id
        out = a%func("loggamma", one_arg)
        ok = .false.
        call exact_value(a, id, order, denominator, exact)
        if (.not. exact) return

        if (denominator == 1_int64) then
            if (order < 1_int64 .or. order > 21_int64) return
            call factorial_i64(int(order - 1_int64), factorial_value, &
                factorial_ok)
            if (.not. factorial_ok) return
            one_arg(1) = a%int(factorial_value)
            call exact_log_value(a, one_arg(1), out, ok)
            if (.not. ok) out = a%func("log", one_arg)
            ok = .true.
            return
        end if

        if (denominator /= 2_int64) return
        if (order < 1_int64 .or. order > 21_int64) return
        if (modulo(order, 2_int64) /= 1_int64) return
        n = int((order - 1_int64)/2_int64)
        call factorial_i64(2*n, factorial_value, factorial_ok)
        if (.not. factorial_ok) return
        call factorial_i64(n, factorial_n, factorial_ok)
        if (.not. factorial_ok) return
        four_power = 1_int64
        do k = 1, n
            call checked_mul(four_power, 4_int64, next_value, product_ok)
            if (.not. product_ok) return
            four_power = next_value
        end do
        call checked_mul(four_power, factorial_n, coefficient_denominator, &
            product_ok)
        if (.not. product_ok) return
        coefficient = a%rat(factorial_value, coefficient_denominator)
        one_arg(1) = a%const("pi")
        square_root_pi = a%func("sqrt", one_arg)
        gamma_value = mul_pair(a, coefficient, square_root_pi)
        one_arg(1) = gamma_value
        out = a%func("log", one_arg)
        ok = .true.
    end subroutine exact_loggamma_value

    subroutine exact_integer_sign(a, id, sign, ok)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        integer, intent(out) :: sign
        logical, intent(out) :: ok
        character(:), allocatable :: text

        sign = 0
        ok = .false.
        select case (a%kind_of(id))
        case (NK_INT)
            if (a%num_of(id) < 0_int64) then
                sign = -1
            else if (a%num_of(id) > 0_int64) then
                sign = 1
            end if
            ok = .true.
        case (NK_BIG_INT)
            text = chars(a%exact_text_of(id))
            if (len(text) == 0) return
            if (text(1:1) == "-") then
                sign = -1
            else if (text == "0") then
                sign = 0
            else
                sign = 1
            end if
            ok = .true.
        end select
    end subroutine exact_integer_sign

    subroutine exact_atan2_value(a, args, out, ok)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: args(:)
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer(int64) :: y_numerator, y_denominator
        integer(int64) :: x_numerator, x_denominator
        logical :: y_exact, x_exact
        integer :: half_pi, quarter_pi, three_quarter_pi

        out = a%func("atan2", args)
        ok = .false.
        if (size(args) /= 2) return
        call exact_value(a, args(1), y_numerator, y_denominator, y_exact)
        if (.not. y_exact) return
        call exact_value(a, args(2), x_numerator, x_denominator, x_exact)
        if (.not. x_exact) return

        half_pi = mul_pair(a, a%rat(1_int64, 2_int64), a%const("pi"))
        quarter_pi = mul_pair(a, a%rat(1_int64, 4_int64), a%const("pi"))
        three_quarter_pi = mul_pair(a, a%rat(3_int64, 4_int64), &
            a%const("pi"))

        if (y_numerator == 0_int64) then
            if (x_numerator > 0_int64) then
                out = a%int(0_int64)
                ok = .true.
            else if (x_numerator < 0_int64) then
                out = a%const("pi")
                ok = .true.
            end if
            return
        end if
        if (x_numerator == 0_int64) then
            if (y_numerator > 0_int64) then
                out = half_pi
                ok = .true.
            else if (y_numerator < 0_int64) then
                out = mul_pair(a, a%rat(-1_int64, 2_int64), &
                    a%const("pi"))
                ok = .true.
            end if
            return
        end if

        if (y_denominator /= x_denominator) return
        if (y_numerator == x_numerator) then
            if (x_numerator > 0_int64) then
                out = quarter_pi
            else
                out = mul_pair(a, a%rat(-3_int64, 4_int64), &
                    a%const("pi"))
            end if
            ok = .true.
            return
        end if
        if (x_numerator == MIN_I64) return
        if (y_numerator == -x_numerator) then
            if (x_numerator > 0_int64) then
                out = mul_pair(a, a%rat(-1_int64, 4_int64), &
                    a%const("pi"))
            else
                out = three_quarter_pi
            end if
            ok = .true.
        end if
    end subroutine exact_atan2_value

    subroutine exact_square_root(a, id, out, ok)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: id
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer(int64) :: numerator, denominator, root_numerator, root_denominator
        logical :: exact, numerator_ok, denominator_ok, negative
        integer :: pair(2)

        out = id
        ok = .false.
        call exact_value(a, id, numerator, denominator, exact)
        if (.not. exact) return
        negative = numerator < 0_int64
        if (negative) then
            if (numerator == MIN_I64) return
            numerator = -numerator
        end if
        call integer_square_root(numerator, root_numerator, numerator_ok)
        call integer_square_root(denominator, root_denominator, denominator_ok)
        if (.not. numerator_ok .or. .not. denominator_ok) return
        if (root_denominator == 1_int64) then
            out = a%int(root_numerator)
        else
            out = a%rat(root_numerator, root_denominator)
        end if
        if (negative) then
            if (root_numerator == 1_int64 .and. &
                root_denominator == 1_int64) then
                out = a%const("i")
            else
                pair(1) = a%const("i")
                pair(2) = out
                out = a%mul(pair)
            end if
        end if
        ok = .true.
    end subroutine exact_square_root

    subroutine exact_absolute_value(a, id, out, ok)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: id
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer(int64) :: numerator, denominator
        logical :: exact

        out = id
        ok = .false.
        call exact_value(a, id, numerator, denominator, exact)
        if (.not. exact) return
        if (numerator < 0_int64) then
            if (numerator == MIN_I64) return
            numerator = -numerator
        end if
        if (denominator == 1_int64) then
            out = a%int(numerator)
        else
            out = a%rat(numerator, denominator)
        end if
        ok = .true.
    end subroutine exact_absolute_value

    subroutine split_negated_argument(a, id, positive, ok)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        integer, intent(out) :: positive
        logical, intent(out) :: ok
        integer :: first, second

        positive = id
        ok = .false.
        if (a%kind_of(id) /= NK_MUL) return
        if (a%nargs_of(id) /= 2) return
        first = a%arg_of(id, 1)
        second = a%arg_of(id, 2)
        if (is_minus_one_id(a, first)) then
            positive = second
        else if (is_minus_one_id(a, second)) then
            positive = first
        else
            return
        end if
        ok = .true.
    end subroutine split_negated_argument

    function is_minus_one_id(a, id) result(yes)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        logical :: yes
        integer(int64) :: numerator, denominator
        logical :: exact

        yes = .false.
        call exact_value(a, id, numerator, denominator, exact)
        if (exact) yes = numerator == -1_int64 .and. denominator == 1_int64
    end function is_minus_one_id

    subroutine exact_sign_value(a, id, out, ok)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: id
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer(int64) :: numerator, denominator
        logical :: exact

        out = id
        ok = .false.
        call exact_value(a, id, numerator, denominator, exact)
        if (.not. exact) return
        if (numerator < 0_int64) then
            out = a%int(-1_int64)
        else if (numerator > 0_int64) then
            out = a%int(1_int64)
        else
            out = a%int(0_int64)
        end if
        ok = .true.
    end subroutine exact_sign_value

    subroutine exact_rounding_value(a, name, id, out, ok)
        type(arena_t), intent(inout) :: a
        character(*), intent(in) :: name
        integer, intent(in) :: id
        integer, intent(out) :: out
        logical, intent(out) :: ok
        integer(int64) :: numerator, denominator, rounded
        logical :: exact

        out = id
        ok = .false.
        call exact_value(a, id, numerator, denominator, exact)
        if (.not. exact) return
        rounded = numerator/denominator
        if (name == "floor") then
            if (numerator < 0_int64 .and. &
                modulo(numerator, denominator) /= 0_int64) then
                rounded = rounded - 1_int64
            end if
        else
            if (numerator > 0_int64 .and. &
                modulo(numerator, denominator) /= 0_int64) then
                rounded = rounded + 1_int64
            end if
        end if
        out = a%int(rounded)
        ok = .true.
    end subroutine exact_rounding_value

    subroutine integer_square_root(value, root, ok)
        integer(int64), intent(in) :: value
        integer(int64), intent(out) :: root
        logical, intent(out) :: ok
        real(dp) :: approximate

        root = 0_int64
        ok = .false.
        if (value < 0_int64) return
        if (value == 0_int64) then
            ok = .true.
            return
        end if
        approximate = sqrt(real(value, dp))
        root = int(approximate, int64)
        if (root < 1_int64) root = 1_int64
        do while (root > value/root)
            root = root - 1_int64
        end do
        do while (root < value/root)
            root = root + 1_int64
        end do
        ok = root*root == value
    end subroutine integer_square_root

    subroutine exact_sine_cosine(a, numerator, denominator, sine, cosine, ok)
        type(arena_t), intent(inout) :: a
        integer(int64), intent(in) :: numerator, denominator
        integer, intent(out) :: sine, cosine
        logical, intent(out) :: ok
        integer :: one(1), half, root2, root2_inverse, root3, half_root3
        integer(int64) :: residue

        sine = a%int(0_int64)
        cosine = a%int(0_int64)
        ok = .false.
        half = a%rat(1_int64, 2_int64)
        one(1) = a%int(2_int64)
        root2 = a%func("sqrt", one)
        root2_inverse = simplify_power(a, root2, a%int(-1_int64))
        one(1) = a%int(3_int64)
        root3 = a%func("sqrt", one)
        half_root3 = mul_pair(a, root3, half)

        select case (denominator)
        case (1_int64)
            residue = modulo(numerator, 2_int64)
            if (residue == 0_int64) then
                cosine = a%int(1_int64)
            else
                cosine = a%int(-1_int64)
            end if
        case (2_int64)
            residue = modulo(numerator, 4_int64)
            select case (residue)
            case (0_int64)
                cosine = a%int(1_int64)
            case (1_int64)
                sine = a%int(1_int64)
            case (2_int64)
                cosine = a%int(-1_int64)
            case (3_int64)
                sine = a%int(-1_int64)
            end select
        case (3_int64)
            residue = modulo(numerator, 6_int64)
            select case (residue)
            case (0_int64)
                cosine = a%int(1_int64)
            case (1_int64)
                sine = half_root3
                cosine = half
            case (2_int64)
                sine = half_root3
                cosine = a%rat(-1_int64, 2_int64)
            case (3_int64)
                cosine = a%int(-1_int64)
            case (4_int64)
                sine = mul_pair(a, a%int(-1_int64), half_root3)
                cosine = a%rat(-1_int64, 2_int64)
            case (5_int64)
                sine = mul_pair(a, a%int(-1_int64), half_root3)
                cosine = half
            end select
        case (4_int64)
            residue = modulo(numerator, 8_int64)
            select case (residue)
            case (0_int64)
                cosine = a%int(1_int64)
            case (1_int64)
                sine = root2_inverse
                cosine = root2_inverse
            case (2_int64)
                sine = a%int(1_int64)
            case (3_int64)
                sine = root2_inverse
                cosine = mul_pair(a, a%int(-1_int64), root2_inverse)
            case (4_int64)
                cosine = a%int(-1_int64)
            case (5_int64)
                sine = mul_pair(a, a%int(-1_int64), root2_inverse)
                cosine = mul_pair(a, a%int(-1_int64), root2_inverse)
            case (6_int64)
                sine = a%int(-1_int64)
            case (7_int64)
                sine = mul_pair(a, a%int(-1_int64), root2_inverse)
                cosine = root2_inverse
            end select
        case (6_int64)
            residue = modulo(numerator, 12_int64)
            select case (residue)
            case (0_int64)
                cosine = a%int(1_int64)
            case (1_int64)
                sine = half
                cosine = half_root3
            case (2_int64)
                sine = half_root3
                cosine = half
            case (3_int64)
                sine = a%int(1_int64)
            case (4_int64)
                sine = half_root3
                cosine = a%rat(-1_int64, 2_int64)
            case (5_int64)
                sine = half
                cosine = mul_pair(a, a%int(-1_int64), half_root3)
            case (6_int64)
                cosine = a%int(-1_int64)
            case (7_int64)
                sine = mul_pair(a, a%int(-1_int64), half)
                cosine = mul_pair(a, a%int(-1_int64), half_root3)
            case (8_int64)
                sine = mul_pair(a, a%int(-1_int64), half_root3)
                cosine = a%rat(-1_int64, 2_int64)
            case (9_int64)
                sine = a%int(-1_int64)
            case (10_int64)
                sine = mul_pair(a, a%int(-1_int64), half_root3)
                cosine = half
            case (11_int64)
                sine = mul_pair(a, a%int(-1_int64), half)
                cosine = half_root3
            end select
        case default
            return
        end select
        ok = .true.
    end subroutine exact_sine_cosine

    !> Recognise q*pi without approximating pi. A symbolic coefficient or a
    !> second transcendental factor is refused, so the exact root fragment
    !> never guesses at an angle.
    subroutine rational_pi_multiple(a, id, numerator, denominator, ok)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id
        integer(int64), intent(out) :: numerator, denominator
        logical, intent(out) :: ok
        integer :: k, factor
        integer(int64) :: factor_numerator, factor_denominator
        integer(int64) :: product_numerator, product_denominator
        logical :: exact, saw_pi, product_ok

        numerator = 1_int64
        denominator = 1_int64
        ok = .false.
        saw_pi = .false.

        if (a%kind_of(id) == NK_CONST) then
            if (chars(a%name_of(id)) == "pi") then
                ok = .true.
            end if
            return
        end if
        if (a%kind_of(id) /= NK_MUL) return

        do k = 1, a%nargs_of(id)
            factor = a%arg_of(id, k)
            if (a%kind_of(factor) == NK_CONST) then
                if (chars(a%name_of(factor)) == "pi") then
                    if (saw_pi) then
                        ok = .false.
                        return
                    end if
                    saw_pi = .true.
                    cycle
                end if
            end if
            call exact_value(a, factor, factor_numerator, factor_denominator, &
                exact)
            if (.not. exact) return
            call fraction_mul(numerator, denominator, factor_numerator, &
                factor_denominator, product_numerator, product_denominator, &
                product_ok)
            if (.not. product_ok) return
            numerator = product_numerator
            denominator = product_denominator
        end do
        ok = saw_pi
    end subroutine rational_pi_multiple

    !> Recognise i*q*pi without approximating pi. Integer and half-integer
    !> multiples are reduced exactly; other fractional multiples remain
    !> exponential nodes for the conservative zero-test fragment.
    subroutine rational_i_pi_multiple(a, id, numerator, denominator, ok)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id
        integer(int64), intent(out) :: numerator, denominator
        logical,        intent(out) :: ok
        integer :: k, factor
        integer(int64) :: factor_numerator, factor_denominator
        integer(int64) :: product_numerator, product_denominator
        logical :: exact, saw_i, saw_pi, product_ok

        numerator = 1_int64
        denominator = 1_int64
        ok = .false.
        saw_i = .false.
        saw_pi = .false.

        if (a%kind_of(id) /= NK_MUL) return
        do k = 1, a%nargs_of(id)
            factor = a%arg_of(id, k)
            if (a%kind_of(factor) == NK_CONST) then
                if (chars(a%name_of(factor)) == "i") then
                    if (saw_i) return
                    saw_i = .true.
                    cycle
                else if (chars(a%name_of(factor)) == "pi") then
                    if (saw_pi) return
                    saw_pi = .true.
                    cycle
                end if
            end if
            call exact_value(a, factor, factor_numerator, factor_denominator, &
                exact)
            if (.not. exact) return
            call fraction_mul(numerator, denominator, factor_numerator, &
                factor_denominator, product_numerator, product_denominator, &
                product_ok)
            if (.not. product_ok) return
            numerator = product_numerator
            denominator = product_denominator
        end do
        ok = saw_i .and. saw_pi
    end subroutine rational_i_pi_multiple

    !> Construct the small exact root-of-unity fragment represented by the
    !> native scalar vocabulary. The denominator is the reduced multiple of pi.
    function exact_periodic_constant(a, numerator, denominator, ok) result(out)
        type(arena_t), target, intent(inout) :: a
        integer(int64), intent(in)    :: numerator, denominator
        integer                       :: out
        logical, intent(out)          :: ok
        integer :: one(1), root, half, half_root, imaginary
        integer :: root_inverse, real_part, imaginary_part

        out = a%int(0_int64)
        ok = .false.
        one(1) = a%int(2_int64)
        half = a%rat(1_int64, 2_int64)

        select case (denominator)
        case (1_int64)
            if (modulo(numerator, 2_int64) == 0_int64) then
                out = a%int(1_int64)
            else
                out = a%int(-1_int64)
            end if
            ok = .true.
        case (2_int64)
            select case (modulo(numerator, 4_int64))
            case (0)
                out = a%int(1_int64)
            case (1)
                out = a%const("i")
            case (2)
                out = a%int(-1_int64)
            case default
                out = mul_pair(a, a%int(-1_int64), a%const("i"))
            end select
            ok = .true.
        case (4_int64)
            root = a%func("sqrt", one)
            root_inverse = simplify_power(a, root, a%int(-1_int64))
            select case (modulo(numerator, 8_int64))
            case (1)
                real_part = a%int(1_int64)
                imaginary_part = a%const("i")
            case (3)
                real_part = a%int(-1_int64)
                imaginary_part = a%const("i")
            case (5)
                real_part = a%int(-1_int64)
                imaginary_part = mul_pair(a, a%int(-1_int64), a%const("i"))
            case (7)
                real_part = a%int(1_int64)
                imaginary_part = mul_pair(a, a%int(-1_int64), a%const("i"))
            case default
                return
            end select
            out = mul_pair(a, add_pair(a, real_part, imaginary_part), &
                root_inverse)
            ok = .true.
        case (3_int64)
            one(1) = a%int(3_int64)
            root = a%func("sqrt", one)
            half_root = mul_pair(a, root, half)
            imaginary = mul_pair(a, a%const("i"), half_root)
            select case (modulo(numerator, 6_int64))
            case (1)
                out = add_pair(a, half, imaginary)
            case (2)
                out = add_pair(a, a%rat(-1_int64, 2_int64), imaginary)
            case (4)
                out = add_pair(a, a%rat(-1_int64, 2_int64), &
                    mul_pair(a, a%int(-1_int64), imaginary))
            case (5)
                out = add_pair(a, half, mul_pair(a, a%int(-1_int64), imaginary))
            case default
                return
            end select
            ok = .true.
        case (6_int64)
            one(1) = a%int(3_int64)
            root = a%func("sqrt", one)
            half_root = mul_pair(a, root, half)
            imaginary = mul_pair(a, a%const("i"), half)
            select case (modulo(numerator, 12_int64))
            case (1)
                out = add_pair(a, half_root, imaginary)
            case (5)
                out = add_pair(a, mul_pair(a, a%int(-1_int64), half_root), &
                    imaginary)
            case (7)
                out = add_pair(a, mul_pair(a, a%int(-1_int64), half_root), &
                    mul_pair(a, a%int(-1_int64), imaginary))
            case (11)
                out = add_pair(a, half_root, &
                    mul_pair(a, a%int(-1_int64), imaginary))
            case default
                return
            end select
            ok = .true.
        end select
    end function exact_periodic_constant

    recursive function expand_id(a, id, memo, stamp, epoch, limit) result(out)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: id
        integer,       intent(inout) :: memo(:)
        integer,       intent(inout) :: stamp(:)
        integer(int64), intent(in) :: epoch
        type(resource_limit_t), intent(inout), optional :: limit
        integer                      :: out
        integer, allocatable :: children(:)
        integer(int64) :: exponent, den, remaining
        integer :: k, base, acc, factor, child
        integer :: unary(1)
        logical :: exact, multinomial_ok
        logical :: refused
        character(:), allocatable :: reason

        if (present(limit)) then
            call resource_visit(limit, "expand", refused, reason)
            if (refused) then
                out = id
                return
            end if
        end if

        if (stamp(id) == epoch) then
            out = memo(id)
            return
        end if

        select case (a%kind_of(id))
        case (NK_ADD)
            allocate (children(a%nargs_of(id)))
            do k = 1, size(children)
                children(k) = expand_id(a, a%arg_of(id, k), memo, stamp, epoch, limit)
            end do
            out = a%add(children)
        case (NK_MUL)
            acc = a%int(1_int64)
            do k = 1, a%nargs_of(id)
                base = expand_id(a, a%arg_of(id, k), memo, stamp, epoch, limit)
                acc = distribute(a, acc, base, limit)
            end do
            out = acc
        case (NK_POW)
            base = expand_id(a, a%arg_of(id, 1), memo, stamp, epoch, limit)
            out = expand_id(a, a%arg_of(id, 2), memo, stamp, epoch, limit)
            call exact_value(a, out, exponent, den, exact)
            if (exact) then
                if (den /= 1_int64) exact = .false.
            end if
            if (exact) then
                if (exponent < 0_int64) exact = .false.
                if (exponent > MAX_EXPAND_POWER) exact = .false.
            end if
            if (exact) then
                multinomial_ok = .false.
                if (exponent == 0_int64) then
                    out = a%int(1_int64)
                    multinomial_ok = .true.
                else if (exponent == 1_int64) then
                    out = base
                    multinomial_ok = .true.
                else if (a%kind_of(base) == NK_ADD) then
                    out = expand_sum_power(a, base, exponent, multinomial_ok, limit)
                    if (.not. multinomial_ok) then
                        out = a%pow(base, a%int(exponent))
                        multinomial_ok = .true.
                    end if
                end if
                if (.not. multinomial_ok) then
                    acc = a%int(1_int64)
                    factor = base
                    remaining = exponent
                    do while (remaining > 0_int64)
                        if (mod(remaining, 2_int64) == 1_int64) then
                            acc = distribute(a, acc, factor, limit)
                            acc = simplify_root_id(a, acc, limit)
                        end if
                        remaining = remaining/2_int64
                        if (remaining > 0_int64) then
                            factor = distribute(a, factor, factor, limit)
                            factor = simplify_root_id(a, factor, limit)
                        end if
                    end do
                    out = acc
                end if
            else
                out = a%pow(base, out)
            end if
        case (NK_FUNC)
            if (a%nargs_of(id) == 1) then
                child = expand_id(a, a%arg_of(id, 1), memo, stamp, epoch, limit)
                unary(1) = child
                out = a%func(chars(a%name_of(id)), unary)
            else
                allocate (children(a%nargs_of(id)))
                do k = 1, size(children)
                    children(k) = expand_id(a, a%arg_of(id, k), memo, stamp, &
                        epoch, limit)
                end do
                out = a%func(chars(a%name_of(id)), children)
            end if
        case default
            out = id
        end select

        stamp(id) = epoch
        memo(id) = out
    end function expand_id

    !> Expand a nonnegative integer power of a sum directly by the multinomial
    !> theorem. This constructs each final monomial once instead of generating
    !> and recollecting the same monomial at every repeated distribution step.
    !> Coefficient or output-size overflow declines the fast path without
    !> changing the expression.
    function expand_sum_power(a, base, exponent, success, limit) result(out)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: base
        integer(int64), intent(in)   :: exponent
        logical,       intent(out)   :: success
        type(resource_limit_t), intent(inout), optional :: limit
        integer                      :: out
        integer(int64), allocatable :: composition(:)
        integer, allocatable :: factors(:), terms(:)
        integer(int64) :: term_count
        integer :: index, nterms
        logical :: count_ok, unique_monomials

        out = base
        success = .false.
        call binomial_nonnegative(exponent + int(a%nargs_of(base) - 1, int64), &
            int(a%nargs_of(base) - 1, int64), term_count, count_ok)
        if (.not. count_ok) return
        if (term_count > MAX_EXPAND_TERMS) return

        nterms = int(term_count)
        allocate (composition(a%nargs_of(base)), source=0_int64)
        success = .true.
        ! Preflight every multinomial coefficient before interning any node.
        ! The bound is not merely an optimization: an int64 overflow must
        ! leave the arena and the original power untouched.
        call validate_multinomial(exponent, 1, composition, success, limit)
        if (.not. success) return

        allocate (factors(a%nargs_of(base) + 1))
        allocate (terms(nterms))
        unique_monomials = multinomial_base_is_independent(a, base)
        index = 0
        success = .true.
        call enumerate_multinomial(a, base, exponent, 1, composition, terms, &
            factors, index, success, limit)
        if (.not. success) return
        if (index /= nterms) then
            success = .false.
            return
        end if
        if (unique_monomials) then
            ! Distinct atomic bases give an injective exponent map, so every
            ! generated monomial is already a distinct canonical term. Avoid
            ! the general coefficient collector in this common case.
            out = a%add(terms)
        else
            out = simplify_add(a, terms)
        end if
    end function expand_sum_power

    !> Whether multinomial terms are guaranteed to be distinct without
    !> polynomial collection. Composite factors can be algebraically
    !> dependent (x and 2*x, x and x**2, ...), so they deliberately retain
    !> the general simplify_add path.
    function multinomial_base_is_independent(a, base) result(independent)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: base
        logical :: independent
        integer :: i, j, operand, numeric_count

        independent = .true.
        numeric_count = 0
        do i = 1, a%nargs_of(base)
            operand = a%arg_of(base, i)
            do j = 1, i - 1
                if (operand == a%arg_of(base, j)) then
                    independent = .false.
                    return
                end if
            end do
            select case (a%kind_of(operand))
            case (NK_INT, NK_RAT, NK_BIG_INT, NK_BIG_RAT, NK_REAL)
                numeric_count = numeric_count + 1
                if (numeric_count > 1) then
                    independent = .false.
                    return
                end if
            case (NK_SYM, NK_FUNC)
                continue
            case default
                independent = .false.
                return
            end select
        end do
    end function multinomial_base_is_independent

    recursive subroutine validate_multinomial(remaining, position, &
            composition, success, limit)
        integer(int64), intent(in)    :: remaining
        integer,        intent(in)    :: position
        integer(int64), intent(inout) :: composition(:)
        logical,        intent(inout) :: success
        type(resource_limit_t), intent(inout), optional :: limit
        integer(int64) :: coefficient, power
        logical :: refused
        character(:), allocatable :: reason

        if (present(limit)) then
            call resource_visit(limit, "expand", refused, reason)
            if (refused) then
                success = .false.
                return
            end if
        end if

        if (.not. success) return
        if (position == size(composition)) then
            composition(position) = remaining
            call multinomial_coefficient(composition, coefficient, success)
            return
        end if

        do power = 0_int64, remaining
            composition(position) = power
            call validate_multinomial(remaining - power, position + 1, &
                composition, success, limit)
            if (.not. success) return
        end do
    end subroutine validate_multinomial

    recursive subroutine enumerate_multinomial(a, base, remaining, position, &
            composition, terms, factors, index, success, limit)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: base, position
        integer(int64), intent(in)   :: remaining
        integer(int64), intent(inout) :: composition(:)
        integer,       intent(inout) :: terms(:), factors(:), index
        logical,       intent(inout) :: success
        type(resource_limit_t), intent(inout), optional :: limit
        integer(int64) :: power
        logical :: refused
        character(:), allocatable :: reason

        if (present(limit)) then
            call resource_visit(limit, "expand", refused, reason)
            if (refused) then
                success = .false.
                return
            end if
        end if

        if (.not. success) return
        if (position == size(composition)) then
            composition(position) = remaining
            index = index + 1
            if (index > size(terms)) then
                success = .false.
                return
            end if
            call build_multinomial_term(a, base, composition, factors, &
                terms(index), success)
            return
        end if

        do power = 0_int64, remaining
            composition(position) = power
            call enumerate_multinomial(a, base, remaining - power, &
                position + 1, composition, terms, factors, index, success, limit)
            if (.not. success) return
        end do
    end subroutine enumerate_multinomial

    subroutine build_multinomial_term(a, base, composition, factors, term, &
            success)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: base
        integer(int64), intent(in)   :: composition(:)
        integer,       intent(inout) :: factors(:)
        integer,       intent(out)   :: term
        logical,       intent(out)   :: success
        integer(int64) :: coefficient
        integer :: i, nf, operand

        call multinomial_coefficient(composition, coefficient, success)
        if (.not. success) then
            term = base
            return
        end if

        nf = 0
        if (coefficient /= 1_int64) then
            nf = nf + 1
            factors(nf) = a%int(coefficient)
        end if
        do i = 1, size(composition)
            if (composition(i) == 0_int64) cycle
            operand = a%arg_of(base, i)
            nf = nf + 1
            if (composition(i) == 1_int64) then
                factors(nf) = operand
            else
                factors(nf) = simplify_power(a, operand, &
                    a%int(composition(i)))
            end if
        end do

        if (nf == 0) then
            term = a%int(1_int64)
        else
            term = simplify_mul(a, factors(1:nf))
        end if
    end subroutine build_multinomial_term

    subroutine multinomial_coefficient(composition, coefficient, success)
        integer(int64), intent(in)  :: composition(:)
        integer(int64), intent(out) :: coefficient
        logical,        intent(out) :: success
        integer(int64) :: remaining, choice, next
        integer :: i
        logical :: choose_ok, product_ok

        remaining = sum(composition)
        coefficient = 1_int64
        success = .true.
        do i = 1, size(composition) - 1
            call binomial_nonnegative(remaining, composition(i), choice, &
                choose_ok)
            if (.not. choose_ok) then
                success = .false.
                return
            end if
            call checked_mul(coefficient, choice, next, product_ok)
            if (.not. product_ok) then
                success = .false.
                return
            end if
            coefficient = next
            remaining = remaining - composition(i)
        end do
    end subroutine multinomial_coefficient

    subroutine binomial_nonnegative(n, k, value, success)
        integer(int64), intent(in)  :: n, k
        integer(int64), intent(out) :: value
        logical,        intent(out) :: success
        integer(int64) :: i, kk, numerator, denominator, divisor, product
        logical :: product_ok

        value = 0_int64
        success = .false.
        if (n < 0_int64) return
        if (k < 0_int64) return
        if (k > n) return

        kk = min(k, n - k)
        value = 1_int64
        do i = 1_int64, kk
            numerator = n - kk + i
            denominator = i
            divisor = gcd_positive(numerator, denominator)
            numerator = numerator/divisor
            denominator = denominator/divisor
            divisor = gcd_positive(value, denominator)
            value = value/divisor
            denominator = denominator/divisor
            call checked_mul(value, numerator, product, product_ok)
            if (.not. product_ok) return
            if (denominator /= 1_int64) then
                if (mod(product, denominator) /= 0_int64) return
                product = product/denominator
            end if
            value = product
        end do
        success = .true.
    end subroutine binomial_nonnegative

    function simplify_root_id(a, id, limit) result(out)
        type(arena_t), target, intent(inout) :: a
        integer,       intent(in)            :: id
        type(resource_limit_t), intent(inout), optional :: limit
        integer                              :: out
        integer, allocatable :: memo(:)
        integer, allocatable :: stamp(:)
        integer(int64) :: epoch

        allocate (memo(a%size()), source=0)
        allocate (stamp(a%size()), source=0)
        epoch = 1_int64
        out = simplify_id(a, id, memo, stamp, epoch, limit)
    end function simplify_root_id

    function distribute(a, left, right, limit) result(out)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: left, right
        type(resource_limit_t), intent(inout), optional :: limit
        integer                      :: out
        integer, allocatable :: terms(:)
        integer :: i, j, nleft, nright, k, lid, rid
        integer :: pair(2)
        logical :: refused
        character(:), allocatable :: reason

        nleft = 1
        if (a%kind_of(left) == NK_ADD) nleft = a%nargs_of(left)
        nright = 1
        if (a%kind_of(right) == NK_ADD) nright = a%nargs_of(right)

        if (nleft == 1 .and. nright == 1) then
            pair(1) = left
            pair(2) = right
            out = a%mul(pair)
            return
        end if

        allocate (terms(nleft*nright))
        k = 0
        do i = 1, nleft
            lid = left
            if (a%kind_of(left) == NK_ADD) lid = a%arg_of(left, i)
            do j = 1, nright
                if (present(limit)) then
                    call resource_visit(limit, "expand", refused, reason)
                    if (refused) then
                        out = left
                        return
                    end if
                end if
                rid = right
                if (a%kind_of(right) == NK_ADD) rid = a%arg_of(right, j)
                k = k + 1
                pair(1) = lid
                pair(2) = rid
                terms(k) = a%mul(pair)
            end do
        end do
        out = a%add(terms)
    end function distribute

    pure function is_exact_scalar_kind(kind) result(exact)
        integer, intent(in) :: kind
        logical             :: exact
        exact = kind == NK_INT .or. kind == NK_RAT .or. &
            kind == NK_BIG_INT .or. kind == NK_BIG_RAT .or. &
            kind == NK_ALGEBRAIC
    end function is_exact_scalar_kind

    pure function coefficient_one() result(coefficient)
        type(exact_coefficient_t) :: coefficient
        coefficient%numerator = 1_int64
    end function coefficient_one

    pure function coefficient_is_zero(coefficient) result(zero)
        type(exact_coefficient_t), intent(in) :: coefficient
        logical                              :: zero
        if (coefficient%algebraic) then
            zero = coefficient%zero
        else
            ! Canonical arbitrary-precision zero is always a compact node.
            zero = coefficient%compact .and. &
                coefficient%numerator == 0_int64
        end if
    end function coefficient_is_zero

    pure function coefficient_is_one(coefficient) result(one)
        type(exact_coefficient_t), intent(in) :: coefficient
        logical                              :: one
        if (coefficient%algebraic) then
            one = coefficient%one
        else
            ! Canonical arbitrary-precision one is always a compact node.
            one = coefficient%compact .and. &
                coefficient%numerator == coefficient%denominator
        end if
    end function coefficient_is_one

    subroutine coefficient_from_node(a, id, coefficient, ok)
        type(arena_t), intent(in)             :: a
        integer, intent(in)                   :: id
        type(exact_coefficient_t), intent(out) :: coefficient
        logical, intent(out)                  :: ok
        type(str_t) :: difference
        type(str_t) :: one_text
        integer :: real_sign, imaginary_sign
        logical :: signs_ok

        coefficient = coefficient_one()
        if (a%kind_of(id) == NK_ALGEBRAIC) then
            coefficient%compact = .false.
            coefficient%algebraic = .true.
            coefficient%id = id
            coefficient%algebraic_text = a%algebraic_text_of(id)
            call algebraic_signs(chars(coefficient%algebraic_text), &
                real_sign, imaginary_sign, signs_ok)
            if (.not. signs_ok) then
                ok = .false.
                return
            end if
            coefficient%zero = real_sign == 0 .and. imaginary_sign == 0
            one_text = algebraic_from_real_text("1", signs_ok)
            if (signs_ok) difference = algebraic_sub( &
                chars(coefficient%algebraic_text), chars(one_text), signs_ok)
            if (signs_ok) then
                call algebraic_signs(chars(difference), real_sign, &
                    imaginary_sign, signs_ok)
                coefficient%one = signs_ok .and. real_sign == 0 .and. &
                    imaginary_sign == 0
            end if
            ok = signs_ok
            return
        end if

        call exact_value(a, id, coefficient%numerator, &
            coefficient%denominator, coefficient%compact)
        ok = coefficient%compact
        if (ok) return
        ok = is_exact_scalar_kind(a%kind_of(id))
        if (ok) coefficient%id = id
    end subroutine coefficient_from_node

    function coefficient_node(a, coefficient) result(id)
        type(arena_t), intent(inout)          :: a
        type(exact_coefficient_t), intent(in) :: coefficient
        integer                               :: id

        if (coefficient%algebraic) then
            id = coefficient%id
        else if (coefficient%compact) then
            id = a%rat(coefficient%numerator, coefficient%denominator)
        else
            id = coefficient%id
        end if
    end function coefficient_node

    subroutine coefficient_add(a, left, right, result, ok)
        type(arena_t), intent(inout)          :: a
        type(exact_coefficient_t), intent(in) :: left, right
        type(exact_coefficient_t), intent(out) :: result
        logical, intent(out)                  :: ok
        type(str_t) :: value, other
        logical :: inserted
        integer :: id

        if (coefficient_is_zero(left)) then
            result = right
            ok = .true.
            return
        end if
        if (coefficient_is_zero(right)) then
            result = left
            ok = .true.
            return
        end if
        if (left%algebraic .or. right%algebraic) then
            call algebraic_coefficient_text(a, left, value, ok)
            if (.not. ok) return
            call algebraic_coefficient_text(a, right, other, ok)
            if (.not. ok) return
            value = algebraic_add(chars(value), chars(other), ok)
            if (.not. ok) return
            id = a%algebraic(chars(value), inserted)
            ok = inserted
            if (.not. ok) return
            call coefficient_from_node(a, id, result, ok)
            return
        end if
        if (left%compact .and. right%compact) then
            call fraction_add(left%numerator, left%denominator, &
                right%numerator, right%denominator, result%numerator, &
                result%denominator, ok)
            if (ok) return
        end if

        id = exact_add_node(a, coefficient_node(a, left), &
            coefficient_node(a, right), ok)
        if (.not. ok) return
        call coefficient_from_node(a, id, result, ok)
    end subroutine coefficient_add

    subroutine coefficient_mul(a, left, right, result, ok)
        type(arena_t), intent(inout)          :: a
        type(exact_coefficient_t), intent(in) :: left, right
        type(exact_coefficient_t), intent(out) :: result
        logical, intent(out)                  :: ok
        type(str_t) :: value, other
        logical :: inserted
        integer :: id

        if (coefficient_is_zero(left) .or. coefficient_is_one(left)) then
            if (coefficient_is_zero(left)) then
                result = left
            else
                result = right
            end if
            ok = .true.
            return
        end if
        if (coefficient_is_zero(right) .or. coefficient_is_one(right)) then
            if (coefficient_is_zero(right)) then
                result = right
            else
                result = left
            end if
            ok = .true.
            return
        end if
        if (left%algebraic .or. right%algebraic) then
            call algebraic_coefficient_text(a, left, value, ok)
            if (.not. ok) return
            call algebraic_coefficient_text(a, right, other, ok)
            if (.not. ok) return
            value = algebraic_mul(chars(value), chars(other), ok)
            if (.not. ok) return
            id = a%algebraic(chars(value), inserted)
            ok = inserted
            if (.not. ok) return
            call coefficient_from_node(a, id, result, ok)
            return
        end if
        if (left%compact .and. right%compact) then
            call fraction_mul(left%numerator, left%denominator, &
                right%numerator, right%denominator, result%numerator, &
                result%denominator, ok)
            if (ok) return
        end if

        id = exact_mul_node(a, coefficient_node(a, left), &
            coefficient_node(a, right), ok)
        if (.not. ok) return
        call coefficient_from_node(a, id, result, ok)
    end subroutine coefficient_mul

    subroutine algebraic_coefficient_text(a, coefficient, value, ok)
        type(arena_t), intent(inout) :: a
        type(exact_coefficient_t), intent(in) :: coefficient
        type(str_t), intent(out) :: value
        logical, intent(out) :: ok
        integer :: id

        if (coefficient%algebraic) then
            value = coefficient%algebraic_text
            ok = .true.
            return
        end if
        id = coefficient_node(a, coefficient)
        value = algebraic_from_real_text(chars(a%exact_text_of(id)), ok)
    end subroutine algebraic_coefficient_text

    function exact_add_node(a, left, right, ok) result(id)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: left, right
        logical,       intent(out)   :: ok
        integer                      :: id
        type(str_t) :: value
        logical :: inserted
        integer(int64) :: n1, d1, n2, d2, n, d

        if (a%kind_of(left) == NK_INT .or. a%kind_of(left) == NK_RAT) then
            if (a%kind_of(right) == NK_INT .or. a%kind_of(right) == NK_RAT) then
                call exact_value(a, left, n1, d1, ok)
                call exact_value(a, right, n2, d2, ok)
                call fraction_add(n1, d1, n2, d2, n, d, ok)
                if (ok) then
                    id = a%rat(n, d)
                    return
                end if
            end if
        end if

        id = 0
        value = exact_add(chars(a%exact_text_of(left)), &
            chars(a%exact_text_of(right)), ok)
        if (.not. ok) return
        id = a%exact(chars(value), inserted)
        ok = inserted
        if (.not. ok) id = 0
    end function exact_add_node

    function exact_mul_node(a, left, right, ok) result(id)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: left, right
        logical,       intent(out)   :: ok
        integer                      :: id
        type(str_t) :: value
        logical :: inserted
        integer(int64) :: n1, d1, n2, d2, n, d

        if (a%kind_of(left) == NK_INT .or. a%kind_of(left) == NK_RAT) then
            if (a%kind_of(right) == NK_INT .or. a%kind_of(right) == NK_RAT) then
                call exact_value(a, left, n1, d1, ok)
                call exact_value(a, right, n2, d2, ok)
                call fraction_mul(n1, d1, n2, d2, n, d, ok)
                if (ok) then
                    id = a%rat(n, d)
                    return
                end if
            end if
        end if

        id = 0
        value = exact_mul(chars(a%exact_text_of(left)), &
            chars(a%exact_text_of(right)), ok)
        if (.not. ok) return
        id = a%exact(chars(value), inserted)
        ok = inserted
        if (.not. ok) id = 0
    end function exact_mul_node

    function exact_pow_node(a, base, exponent, ok) result(id)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: base
        integer(int64), intent(in)   :: exponent
        logical,       intent(out)   :: ok
        integer                      :: id
        type(str_t) :: value
        logical :: inserted
        integer(int64) :: bn, bd, n, d

        if (a%kind_of(base) == NK_INT .or. a%kind_of(base) == NK_RAT) then
            call exact_value(a, base, bn, bd, ok)
            call fraction_power(bn, bd, exponent, n, d, ok)
            if (ok) then
                id = a%rat(n, d)
                return
            end if
        end if

        if (a%kind_of(base) == NK_ALGEBRAIC) then
            value = algebraic_pow(chars(a%algebraic_text_of(base)), exponent, ok)
            if (.not. ok) return
            id = a%algebraic(chars(value), inserted)
            ok = inserted
            return
        end if

        id = 0
        value = exact_pow(chars(a%exact_text_of(base)), exponent, ok)
        if (.not. ok) return
        id = a%exact(chars(value), inserted)
        ok = inserted
        if (.not. ok) id = 0
    end function exact_pow_node

    subroutine exact_value(a, id, n, d, exact)
        type(arena_t), intent(in)  :: a
        integer,       intent(in)  :: id
        integer(int64), intent(out) :: n, d
        logical,       intent(out) :: exact

        exact = .true.
        select case (a%kind_of(id))
        case (NK_INT)
            n = a%num_of(id)
            d = 1_int64
        case (NK_RAT)
            n = a%num_of(id)
            d = a%den_of(id)
        case default
            n = 0_int64
            d = 1_int64
            exact = .false.
        end select
    end subroutine exact_value

    function contains_negative_power(a, id) result(found)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        logical :: found
        logical, allocatable :: visited(:)
        allocate(visited(a%size()), source=.false.)
        found = visit_negative_power(a, id, visited)
    end function contains_negative_power

    recursive function visit_negative_power(a, id, visited) result(found)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        logical, intent(inout) :: visited(:)
        logical :: found
        integer(int64) :: exponent, denominator
        integer :: k
        logical :: exact

        found = .false.
        if (visited(id)) return
        visited(id) = .true.
        if (a%kind_of(id) == NK_POW) then
            call exact_value(a, a%arg_of(id, 2), exponent, denominator, exact)
            if (exact) then
                if (denominator == 1_int64 .and. exponent < 0_int64) then
                    found = .true.
                    return
                end if
            end if
        end if
        select case (a%kind_of(id))
        case (NK_ADD, NK_MUL, NK_FUNC, NK_POW)
            do k = 1, a%nargs_of(id)
                if (visit_negative_power(a, a%arg_of(id, k), visited)) then
                    found = .true.
                    return
                end if
            end do
        end select
    end function visit_negative_power

    function has_symbolic_denominator(a, id) result(found)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id
        logical                   :: found
        logical, allocatable :: seen(:)

        allocate (seen(a%size()), source=.false.)
        found = .false.
        call find_symbolic_denominator(a, id, seen, found)
    end function has_symbolic_denominator

    recursive subroutine find_symbolic_denominator(a, id, seen, found)
        type(arena_t), intent(in)    :: a
        integer,       intent(in)    :: id
        logical,       intent(inout) :: seen(:), found
        integer(int64) :: exponent, denominator
        integer :: base, k
        logical :: exact

        if (found) return
        if (seen(id)) return
        seen(id) = .true.

        if (a%kind_of(id) == NK_POW) then
            call exact_value(a, a%arg_of(id, 2), exponent, denominator, exact)
            if (exact) then
                if (denominator == 1_int64 .and. exponent < 0_int64) then
                    base = a%arg_of(id, 1)
                    if (.not. definitely_nonzero(a, base)) then
                        found = .true.
                        return
                    end if
                end if
            end if
        end if

        do k = 1, a%nargs_of(id)
            call find_symbolic_denominator(a, a%arg_of(id, k), seen, found)
            if (found) return
        end do
    end subroutine find_symbolic_denominator

    function definitely_nonzero(a, id) result(nonzero)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id
        logical                   :: nonzero
        integer :: real_sign, imaginary_sign
        logical :: signs_ok

        select case (a%kind_of(id))
        case (NK_INT, NK_RAT)
            nonzero = a%num_of(id) /= 0_int64
        case (NK_BIG_INT, NK_BIG_RAT)
            ! Canonical zero always downcasts to NK_INT.
            nonzero = .true.
        case (NK_REAL)
            nonzero = a%real_of(id) /= 0.0_dp
        case (NK_ALGEBRAIC)
            call algebraic_signs(chars(a%algebraic_text_of(id)), &
                real_sign, imaginary_sign, signs_ok)
            if (signs_ok) then
                nonzero = real_sign /= 0 .or. imaginary_sign /= 0
            else
                nonzero = .false.
            end if
        case default
            nonzero = .false.
        end select
    end function definitely_nonzero

    !> True when the logarithms in e may be linearly dependent, so that a
    !> nonzero normal form proves nothing: a logarithm of a constant
    !> (log(6) = log(2) + log(3)), or two whose arguments have a constant ratio
    !> (log(3*x + 3) = log(3) + log(x + 1)). A ratio that cannot be cancelled
    !> counts as dependent.
    logical function dependent_logarithms(e) result(found)
        type(expr_t), intent(in) :: e
        type(expr_t) :: ratio, cancelled
        integer, allocatable :: logs(:)
        character(:), allocatable :: reason
        integer :: i, j, inverse
        logical :: ok
        found = .false.
        allocate (logs(0))
        call collect_logarithms(e%a, e%id, logs)
        do i = 1, size(logs)
            if (.not. has_symbol_id(e%a, e%a%arg_of(logs(i), 1))) then
                found = .true.
                return
            end if
        end do
        ratio = e
        do i = 1, size(logs)
            do j = i + 1, size(logs)
                inverse = e%a%pow(e%a%arg_of(logs(j), 1), e%a%int(-1_int64))
                ratio%id = e%a%mul([e%a%arg_of(logs(i), 1), inverse])
                call poly_cancel(e%a, ratio, cancelled, ok, reason)
                if (.not. ok) then
                    found = .true.
                else
                    found = .not. has_symbol_id(cancelled%a, cancelled%id)
                end if
                if (found) return
            end do
        end do
    end function dependent_logarithms

    recursive subroutine collect_logarithms(a, id, logs)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        integer, allocatable, intent(inout) :: logs(:)
        integer :: k
        if (a%kind_of(id) == NK_FUNC) then
            if (chars(a%name_of(id)) == "log" .and. a%nargs_of(id) == 1) then
                if (.not. any(logs == id)) logs = [logs, id]
            end if
        end if
        do k = 1, a%nargs_of(id)
            call collect_logarithms(a, a%arg_of(id, k), logs)
        end do
    end subroutine collect_logarithms

    recursive logical function has_symbol_id(a, id) result(found)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        integer :: k
        found = a%kind_of(id) == NK_SYM
        if (found) return
        do k = 1, a%nargs_of(id)
            if (has_symbol_id(a, a%arg_of(id, k))) then
                found = .true.
                return
            end if
        end do
    end function has_symbol_id

    recursive function has_branch_sensitive_power(a, id) result(found)
        type(arena_t), intent(in) :: a
        integer, intent(in)       :: id
        logical                   :: found
        integer                   :: k
        integer(int64)            :: numerator, denominator
        logical                   :: exact

        found = .false.
        select case (a%kind_of(id))
        case (NK_FUNC)
            if (chars(a%name_of(id)) == "sqrt") then
                found = .true.
                return
            end if
        case (NK_POW)
            call exact_value(a, a%arg_of(id, 2), numerator, denominator, exact)
            if (exact) then
                if (denominator /= 1_int64) then
                    found = .true.
                    return
                end if
            else if (.not. is_euler_base(a, a%arg_of(id, 1))) then
                ! x**l with symbolic l is exp(l log x): branch sensitive, and
                ! the normal form does not merge x*x**(l-1) with x**l, so a
                ! leftover residual refutes nothing.
                found = .true.
                return
            end if
        end select

        do k = 1, a%nargs_of(id)
            if (has_branch_sensitive_power(a, a%arg_of(id, k))) then
                found = .true.
                return
            end if
        end do
    end function has_branch_sensitive_power

    logical function is_euler_base(a, id)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id

        is_euler_base = .false.
        if (a%kind_of(id) == NK_CONST) is_euler_base = chars(a%name_of(id)) == "e"
    end function is_euler_base

    function is_zero_id(a, id) result(yes)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id
        logical                   :: yes

        yes = .false.
        select case (a%kind_of(id))
        case (NK_INT, NK_RAT)
            yes = a%num_of(id) == 0_int64
        case (NK_REAL)
            yes = a%real_of(id) == 0.0_dp
        case (NK_ALGEBRAIC)
            yes = is_algebraic_zero_id(a, id)
        end select
    end function is_zero_id

    !> A structural NaN/undefined sentinel is absorbing for the supported
    !> arithmetic heads. Keep this test in the native simplifier's one domain
    !> helper rather than teaching every coefficient and function rule about
    !> one special constant. Unknown applied heads remain opaque: their domain
    !> semantics are not ours to guess.
    function has_nan_operand(a, ids) result(found)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: ids(:)
        logical                   :: found
        integer                   :: k

        found = .false.
        do k = 1, size(ids)
            if (is_nan_id(a, ids(k))) then
                found = .true.
                return
            end if
        end do
    end function has_nan_operand

    function is_nan_id(a, id) result(yes)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id
        logical                   :: yes

        yes = a%kind_of(id) == NK_CONST .and. &
            chars(a%name_of(id)) == "nan"
    end function is_nan_id

    function nan_node(a) result(id)
        type(arena_t), intent(inout) :: a
        integer                     :: id

        id = a%const("nan")
    end function nan_node

    function nan_propagates_function(name, a, args) result(yes)
        character(*),  intent(in) :: name
        type(arena_t), intent(in)  :: a
        integer,       intent(in)  :: args(:)
        logical                    :: yes

        yes = .false.
        if (.not. has_nan_operand(a, args)) return
        select case (name)
        case ("sin", "cos", "tan", "asin", "acos", "atan", "atan2", &
                "sinh", "cosh", "tanh", "asinh", "acosh", "atanh", &
                "exp", "log", "sqrt", "abs", "erf", "erfc", "gamma", &
                "loggamma", "log10", "floor", "ceiling", "sign", &
                "csc", "sec", "cot", "csch", "sech", "coth")
            yes = .true.
        end select
    end function nan_propagates_function

    subroutine simplify_domain_add(a, operands, out, applied)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: operands(:)
        integer,       intent(out)   :: out
        logical,       intent(out)   :: applied
        integer :: i, domain, direction
        integer :: positive_oo, negative_oo, zoo_count
        logical :: known, contains_domain, has_zero

        applied = .false.
        positive_oo = 0
        negative_oo = 0
        zoo_count = 0
        do i = 1, size(operands)
            call classify_domain_id(a, operands(i), domain, direction, known, &
                contains_domain, has_zero)
            if (.not. known) return
            if (.not. contains_domain) cycle
            if (domain == DOMAIN_ZOO) then
                zoo_count = zoo_count + 1
            else if (domain == DOMAIN_OO) then
                if (direction < 0) then
                    negative_oo = negative_oo + 1
                else
                    positive_oo = positive_oo + 1
                end if
            else
                return
            end if
        end do

        if (positive_oo + negative_oo + zoo_count == 0) return
        applied = .true.
        if (zoo_count > 0) then
            if (zoo_count > 1 .or. positive_oo + negative_oo > 0) then
                out = nan_node(a)
            else
                out = a%const("zoo")
            end if
        else if (positive_oo > 0 .and. negative_oo > 0) then
            out = nan_node(a)
        else if (positive_oo > 0) then
            out = a%const("oo")
        else
            out = signed_oo_node(a, -1)
        end if
    end subroutine simplify_domain_add

    subroutine simplify_domain_mul(a, operands, out, applied)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: operands(:)
        integer,       intent(out)   :: out
        logical,       intent(out)   :: applied
        integer :: i, domain, direction, infinity_direction
        logical :: known, contains_domain, has_zero
        logical :: have_domain, have_oo, have_zoo, all_known, any_zero

        applied = .false.
        have_domain = .false.
        have_oo = .false.
        have_zoo = .false.
        all_known = .true.
        any_zero = .false.
        infinity_direction = 1
        do i = 1, size(operands)
            call classify_domain_id(a, operands(i), domain, direction, known, &
                contains_domain, has_zero)
            all_known = all_known .and. known
            any_zero = any_zero .or. has_zero
            if (.not. contains_domain) then
                if (known .and. .not. has_zero) then
                    infinity_direction = infinity_direction * direction
                end if
                cycle
            end if
            have_domain = .true.
            if (domain == DOMAIN_ZOO) then
                have_zoo = .true.
            else if (domain == DOMAIN_OO) then
                have_oo = .true.
                infinity_direction = infinity_direction * direction
            end if
        end do

        if (.not. have_domain) return
        if (any_zero) then
            applied = .true.
            out = nan_node(a)
            return
        end if
        if (.not. all_known) return

        applied = .true.
        if (have_zoo) then
            out = a%const("zoo")
        else if (have_oo) then
            out = signed_oo_node(a, infinity_direction)
        else
            applied = .false.
        end if
    end subroutine simplify_domain_mul

    subroutine simplify_domain_power(a, base, exponent, denominator, out, &
            applied)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: base
        integer(int64), intent(in)   :: exponent, denominator
        integer,       intent(out)   :: out
        logical,       intent(out)   :: applied
        integer :: domain, direction
        integer :: phase_id, phase_sign, pair(2)
        integer(int64) :: phase_numerator
        logical :: known, contains_domain, has_zero

        applied = .false.
        call classify_domain_id(a, base, domain, direction, known, &
            contains_domain, has_zero)
        if (.not. known .or. .not. contains_domain .or. has_zero) return
        if (domain /= DOMAIN_OO .and. domain /= DOMAIN_ZOO) return

        if (exponent < 0_int64) then
            applied = .true.
            out = a%int(0_int64)
        else if (domain == DOMAIN_ZOO) then
            applied = .true.
            out = a%const("zoo")
        else if (direction >= 0) then
            applied = .true.
            out = a%const("oo")
        else if (denominator == 1_int64) then
            applied = .true.
            if (modulo(exponent, 2_int64) == 1_int64) then
                out = signed_oo_node(a, -1)
            else
                out = a%const("oo")
            end if
        else if (denominator == 2_int64 .and. &
                modulo(exponent, 2_int64) == 1_int64) then
            applied = .true.
            if (modulo(exponent, 4_int64) == 1_int64) then
                out = imaginary_oo_node(a, 1)
            else
                out = imaginary_oo_node(a, -1)
            end if
        else if (denominator > 1_int64) then
            ! For a positive rational exponent, SymPy keeps the principal
            ! phase explicit: (-oo)**(p/q) = oo*(-1)**(p/q). Reduce p modulo
            ! 2q so the result has the same compact phase normal form as the
            ! oracle, including the sign change after one full real power.
            applied = .true.
            phase_numerator = modulo(exponent, 2_int64*denominator)
            phase_sign = 1
            if (phase_numerator > denominator) then
                phase_numerator = phase_numerator - denominator
                phase_sign = -1
            end if
            if (phase_numerator == 0_int64) then
                out = signed_oo_node(a, phase_sign)
            else if (phase_numerator == denominator) then
                out = signed_oo_node(a, -phase_sign)
            else
                phase_id = a%pow(a%int(-1_int64), &
                    a%rat(phase_numerator, denominator))
                pair(1) = signed_oo_node(a, phase_sign)
                pair(2) = phase_id
                out = a%mul(pair)
            end if
        else
            return
        end if
    end subroutine simplify_domain_power

    recursive subroutine classify_domain_id(a, id, domain, direction, known, &
            contains_domain, has_zero)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id
        integer,       intent(out) :: domain, direction
        logical,       intent(out) :: known, contains_domain, has_zero
        integer :: factor_domain, factor_direction, k
        logical :: factor_known, factor_contains, factor_zero
        integer :: scalar_sign
        logical :: scalar_known

        domain = DOMAIN_NONE
        direction = 1
        known = .true.
        contains_domain = .false.
        has_zero = .false.
        select case (a%kind_of(id))
        case (NK_CONST)
            select case (chars(a%name_of(id)))
            case ("oo")
                domain = DOMAIN_OO
                contains_domain = .true.
            case ("zoo")
                domain = DOMAIN_ZOO
                contains_domain = .true.
                direction = 0
            case default
                known = .false.
            end select
        case (NK_MUL)
            do k = 1, a%nargs_of(id)
                call classify_domain_id(a, a%arg_of(id, k), factor_domain, &
                    factor_direction, factor_known, factor_contains, factor_zero)
                known = known .and. factor_known
                has_zero = has_zero .or. factor_zero
                if (.not. factor_contains) then
                    if (factor_known .and. .not. factor_zero) then
                        direction = direction * factor_direction
                    end if
                    cycle
                end if
                contains_domain = .true.
                if (factor_domain == DOMAIN_ZOO) then
                    domain = DOMAIN_ZOO
                    direction = 0
                else if (factor_domain == DOMAIN_OO .and. domain /= DOMAIN_ZOO) then
                    domain = DOMAIN_OO
                    direction = direction * factor_direction
                end if
            end do
            if (.not. contains_domain) then
                known = .false.
                return
            end if
        case default
            call finite_scalar_sign(a, id, scalar_sign, scalar_known)
            if (scalar_known) then
                direction = scalar_sign
                has_zero = scalar_sign == 0
            else
                known = .false.
            end if
        end select
    end subroutine classify_domain_id

    subroutine finite_scalar_sign(a, id, sign, known)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id
        integer,       intent(out) :: sign
        logical,       intent(out) :: known
        integer :: real_sign, imaginary_sign
        logical :: signs_ok
        integer(int64) :: numerator
        character(:), allocatable :: text

        sign = 0
        known = .true.
        select case (a%kind_of(id))
        case (NK_INT, NK_RAT)
            numerator = a%num_of(id)
            if (numerator > 0_int64) then
                sign = 1
            else if (numerator < 0_int64) then
                sign = -1
            end if
        case (NK_BIG_INT, NK_BIG_RAT)
            text = chars(a%exact_text_of(id))
            if (text(1:1) == "-") sign = -1
            if (text(1:1) /= "-") sign = 1
        case (NK_REAL)
            if (a%real_of(id) > 0.0_dp) then
                sign = 1
            else if (a%real_of(id) < 0.0_dp) then
                sign = -1
            end if
        case (NK_ALGEBRAIC)
            call algebraic_signs(chars(a%algebraic_text_of(id)), real_sign, &
                imaginary_sign, signs_ok)
            if (signs_ok .and. imaginary_sign == 0) then
                sign = real_sign
            else
                known = .false.
            end if
        case default
            known = .false.
        end select
    end subroutine finite_scalar_sign

    function signed_oo_node(a, direction) result(id)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: direction
        integer :: id
        integer :: pair(2)

        if (direction >= 0) then
            id = a%const("oo")
        else
            pair(1) = a%int(-1_int64)
            pair(2) = a%const("oo")
            id = a%mul(pair)
        end if
    end function signed_oo_node

    function imaginary_oo_node(a, direction) result(id)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: direction
        integer :: id, pair(2)

        pair(1) = a%const("i")
        pair(2) = signed_oo_node(a, direction)
        id = a%mul(pair)
    end function imaginary_oo_node

    function signed_half_pi_node(a, direction) result(id)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: direction
        integer :: id, half_pi

        half_pi = mul_pair(a, a%rat(1_int64, 2_int64), a%const("pi"))
        if (direction >= 0) then
            id = half_pi
        else
            id = mul_pair(a, a%int(-1_int64), half_pi)
        end if
    end function signed_half_pi_node

    function imaginary_half_pi_node(a, direction) result(id)
        type(arena_t), intent(inout) :: a
        integer,       intent(in)    :: direction
        integer :: id

        id = mul_pair(a, a%const("i"), signed_half_pi_node(a, direction))
    end function imaginary_half_pi_node

    subroutine simplify_domain_function(a, name, args, out, applied)
        type(arena_t), intent(inout) :: a
        character(*),  intent(in)    :: name
        integer,       intent(in)    :: args(:)
        integer,       intent(out)   :: out
        logical,       intent(out)   :: applied
        integer(int64) :: degree, order, denominator
        integer :: domain, direction
        integer :: y_domain, y_direction, x_domain, x_direction
        logical :: exact_degree, exact_order
        logical :: known, contains_domain, has_zero
        logical :: y_known, y_contains_domain, y_has_zero
        logical :: x_known, x_contains_domain, x_has_zero

        applied = .false.
        if (size(args) == 3) then
            if (name /= "legendrep") return
            call exact_value(a, args(1), degree, denominator, exact_degree)
            if (.not. exact_degree .or. denominator /= 1_int64) return
            if (degree <= -4_int64) then
                degree = 3_int64
            else if (degree == -3_int64) then
                degree = 2_int64
            else if (degree == -2_int64) then
                degree = 1_int64
            else if (degree == -1_int64) then
                degree = 0_int64
            end if
            call exact_value(a, args(2), order, denominator, exact_order)
            if (.not. exact_order .or. denominator /= 1_int64 .or. &
                order /= 0_int64) return
            call classify_domain_id(a, args(3), domain, direction, known, &
                contains_domain, has_zero)
            if (.not. known .or. .not. contains_domain .or. has_zero) return
            if (domain /= DOMAIN_OO .and. domain /= DOMAIN_ZOO) return
            applied = .true.
            if (degree == 0_int64) then
                out = a%int(1_int64)
            else if (degree >= 3_int64) then
                out = a%const("nan")
            else if (domain == DOMAIN_ZOO) then
                out = a%const("zoo")
            else if (direction > 0 .or. modulo(degree, 2_int64) == 0_int64) then
                out = a%const("oo")
            else
                out = signed_oo_node(a, -1)
            end if
            return
        end if
        if (size(args) == 2) then
            select case (name)
            case ("atan2")
                call classify_domain_id(a, args(1), y_domain, y_direction, &
                    y_known, y_contains_domain, y_has_zero)
                call classify_domain_id(a, args(2), x_domain, x_direction, &
                    x_known, x_contains_domain, x_has_zero)
                if (.not. y_known .or. .not. x_known .or. &
                    .not. y_contains_domain .or. .not. x_contains_domain) return
                if (y_domain /= DOMAIN_OO .or. x_domain /= DOMAIN_OO .or. &
                    y_has_zero .or. x_has_zero) return
                applied = .true.
                if (x_direction > 0) then
                    out = a%int(0_int64)
                else if (y_direction > 0) then
                    out = a%const("pi")
                else
                    out = mul_pair(a, a%int(-1_int64), a%const("pi"))
                end if
            case ("besselj", "besseli")
                call classify_domain_id(a, args(2), domain, direction, &
                    known, contains_domain, has_zero)
                if (.not. known .or. .not. contains_domain .or. has_zero) return
                if (domain /= DOMAIN_OO) return
                if (name == "besselj") then
                    applied = .true.
                    out = a%int(0_int64)
                else if (direction > 0) then
                    applied = .true.
                    out = a%const("oo")
                else if (is_nan_id(a, args(1))) then
                    applied = .true.
                    out = nan_node(a)
                else
                    call exact_value(a, args(1), order, denominator, exact_order)
                    if (exact_order .and. denominator == 1_int64) then
                        applied = .true.
                        if (modulo(order, 2_int64) == 0_int64) then
                            out = a%const("oo")
                        else
                            out = signed_oo_node(a, -1)
                        end if
                    else if (.not. exact_order) then
                        applied = .true.
                        out = mul_pair(a, a%pow(a%int(-1_int64), args(1)), &
                            a%const("oo"))
                    end if
                end if
            end select
            return
        end if
        if (size(args) /= 1) return
        call classify_domain_id(a, args(1), domain, direction, known, &
            contains_domain, has_zero)
        if (.not. known .or. .not. contains_domain .or. has_zero) return

        select case (name)
        case ("sqrt")
            applied = .true.
            if (domain == DOMAIN_ZOO) then
                out = a%const("zoo")
            else if (direction < 0) then
                out = imaginary_oo_node(a, 1)
            else
                out = a%const("oo")
            end if
        case ("abs")
            applied = .true.
            out = a%const("oo")
        case ("exp")
            applied = .true.
            if (domain == DOMAIN_ZOO) then
                out = nan_node(a)
            else if (direction < 0) then
                out = a%int(0_int64)
            else
                out = a%const("oo")
            end if
        case ("log")
            applied = .true.
            if (domain == DOMAIN_ZOO) then
                out = a%const("zoo")
            else
                out = a%const("oo")
            end if
        case ("sin", "cos", "tan")
            if (domain /= DOMAIN_ZOO) return
            applied = .true.
            out = nan_node(a)
        case ("sign")
            if (domain == DOMAIN_ZOO) return
            applied = .true.
            if (direction < 0) then
                out = a%int(-1_int64)
            else
                out = a%int(1_int64)
            end if
        case ("floor", "ceiling")
            applied = .true.
            if (domain == DOMAIN_ZOO) then
                out = a%const("zoo")
            else
                out = signed_oo_node(a, direction)
            end if
        case ("sinh")
            applied = .true.
            if (domain == DOMAIN_ZOO) then
                out = nan_node(a)
            else
                out = signed_oo_node(a, direction)
            end if
        case ("cosh")
            applied = .true.
            if (domain == DOMAIN_ZOO) then
                out = nan_node(a)
            else
                out = a%const("oo")
            end if
        case ("tanh")
            applied = .true.
            if (domain == DOMAIN_ZOO) then
                out = nan_node(a)
            else if (direction < 0) then
                out = a%int(-1_int64)
            else
                out = a%int(1_int64)
            end if
        case ("asin")
            applied = .true.
            if (domain == DOMAIN_ZOO) then
                out = a%const("zoo")
            else
                out = imaginary_oo_node(a, -direction)
            end if
        case ("acos")
            applied = .true.
            if (domain == DOMAIN_ZOO) then
                out = a%const("zoo")
            else
                out = imaginary_oo_node(a, direction)
            end if
        case ("atan")
            if (domain == DOMAIN_ZOO) return
            applied = .true.
            out = signed_half_pi_node(a, direction)
        case ("asinh")
            applied = .true.
            if (domain == DOMAIN_ZOO) then
                out = a%const("zoo")
            else
                out = signed_oo_node(a, direction)
            end if
        case ("acosh")
            applied = .true.
            if (domain == DOMAIN_ZOO) then
                out = a%const("zoo")
            else
                out = a%const("oo")
            end if
        case ("atanh")
            if (domain == DOMAIN_ZOO) return
            applied = .true.
            out = imaginary_half_pi_node(a, -direction)
        case ("csch", "sech")
            applied = .true.
            if (domain == DOMAIN_ZOO) then
                out = nan_node(a)
            else
                out = a%int(0_int64)
            end if
        case ("coth")
            applied = .true.
            if (domain == DOMAIN_ZOO) then
                out = nan_node(a)
            else if (direction < 0) then
                out = a%int(-1_int64)
            else
                out = a%int(1_int64)
            end if
        case ("erf")
            if (domain == DOMAIN_ZOO) return
            applied = .true.
            if (direction < 0) then
                out = a%int(-1_int64)
            else
                out = a%int(1_int64)
            end if
        case ("erfc")
            if (domain == DOMAIN_ZOO) return
            applied = .true.
            if (direction < 0) then
                out = a%int(2_int64)
            else
                out = a%int(0_int64)
            end if
        case ("gamma", "factorial")
            if (domain == DOMAIN_ZOO .or. direction < 0) return
            applied = .true.
            out = a%const("oo")
        case ("loggamma")
            applied = .true.
            if (domain == DOMAIN_OO .and. direction >= 0) then
                out = a%const("oo")
            else
                out = a%const("zoo")
            end if
        end select
    end subroutine simplify_domain_function

    function is_one_id(a, id) result(yes)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id
        logical                   :: yes

        yes = .false.
        select case (a%kind_of(id))
        case (NK_INT, NK_RAT)
            yes = a%num_of(id) == a%den_of(id)
        case (NK_REAL)
            yes = a%real_of(id) == 1.0_dp
        case (NK_ALGEBRAIC)
            yes = is_algebraic_one_id(a, id)
        end select
    end function is_one_id

    function is_algebraic_zero_id(a, id) result(yes)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id
        logical                   :: yes
        integer :: real_sign, imaginary_sign
        logical :: ok

        yes = .false.
        call algebraic_signs(chars(a%algebraic_text_of(id)), real_sign, &
            imaginary_sign, ok)
        if (ok) yes = real_sign == 0 .and. imaginary_sign == 0
    end function is_algebraic_zero_id

    function is_algebraic_one_id(a, id) result(yes)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id
        logical                   :: yes
        type(str_t) :: one_text, difference
        integer :: real_sign, imaginary_sign
        logical :: ok

        yes = .false.
        one_text = algebraic_from_re_im("1", "0", ok)
        if (.not. ok) return
        difference = algebraic_sub(chars(a%algebraic_text_of(id)), &
            chars(one_text), ok)
        if (.not. ok) return
        call algebraic_signs(chars(difference), real_sign, imaginary_sign, ok)
        if (ok) yes = real_sign == 0 .and. imaginary_sign == 0
    end function is_algebraic_one_id

    subroutine fraction_add(n1, d1, n2, d2, n, d, ok)
        integer(int64), intent(in)  :: n1, d1, n2, d2
        integer(int64), intent(out) :: n, d
        logical,        intent(out) :: ok
        integer(int64) :: g, m1, m2, a1, a2, divisor

        g = gcd_positive(d1, d2)
        m1 = d2/g
        m2 = d1/g
        call checked_mul(n1, m1, a1, ok)
        if (.not. ok) return
        call checked_mul(n2, m2, a2, ok)
        if (.not. ok) return
        call checked_add(a1, a2, n, ok)
        if (.not. ok) return
        call checked_mul(d1, m1, d, ok)
        if (.not. ok) return
        if (n == MIN_I64) then
            ok = .false.
            return
        end if
        divisor = gcd_positive(abs(n), d)
        n = n/divisor
        d = d/divisor
    end subroutine fraction_add

    subroutine fraction_mul(n1, d1, n2, d2, n, d, ok)
        integer(int64), intent(in)  :: n1, d1, n2, d2
        integer(int64), intent(out) :: n, d
        logical,        intent(out) :: ok
        integer(int64) :: g1, g2, an1, an2, ad1, ad2

        ok = .false.
        if (n1 == MIN_I64) return
        if (n2 == MIN_I64) return
        g1 = gcd_positive(abs(n1), d2)
        g2 = gcd_positive(abs(n2), d1)
        an1 = n1/g1
        ad2 = d2/g1
        an2 = n2/g2
        ad1 = d1/g2
        call checked_mul(an1, an2, n, ok)
        if (.not. ok) return
        call checked_mul(ad1, ad2, d, ok)
    end subroutine fraction_mul

    subroutine fraction_power(bn, bd, exponent, n, d, ok)
        integer(int64), intent(in)  :: bn, bd, exponent
        integer(int64), intent(out) :: n, d
        logical,        intent(out) :: ok
        integer(int64) :: k, count, pn, pd, next_n, next_d

        ok = .false.
        n = 1_int64
        d = 1_int64
        if (bn == MIN_I64) return
        if (exponent == MIN_I64) return
        count = abs(exponent)
        if (count > 64_int64) return
        if (exponent < 0_int64) then
            if (bn == 0_int64) return
            pn = bd
            pd = bn
            if (pd < 0_int64) then
                pn = -pn
                pd = -pd
            end if
        else
            pn = bn
            pd = bd
        end if

        ok = .true.
        do k = 1_int64, count
            call fraction_mul(n, d, pn, pd, next_n, next_d, ok)
            if (.not. ok) return
            n = next_n
            d = next_d
        end do
    end subroutine fraction_power

    subroutine checked_add(x, y, result, ok)
        integer(int64), intent(in)  :: x, y
        integer(int64), intent(out) :: result
        logical,        intent(out) :: ok

        ok = .false.
        result = 0_int64
        if (y > 0_int64) then
            if (x > MAX_I64 - y) return
        else if (y < 0_int64) then
            if (x < MIN_I64 - y) return
        end if
        result = x + y
        ok = .true.
    end subroutine checked_add

    subroutine checked_mul(x, y, result, ok)
        integer(int64), intent(in)  :: x, y
        integer(int64), intent(out) :: result
        logical,        intent(out) :: ok

        ok = .false.
        result = 0_int64
        if (x == 0_int64 .or. y == 0_int64) then
            ok = .true.
            return
        end if

        if (x > 0_int64) then
            if (y > 0_int64) then
                if (x > MAX_I64/y) return
            else
                if (y < MIN_I64/x) return
            end if
        else
            if (y > 0_int64) then
                if (x < MIN_I64/y) return
            else
                if (y < MAX_I64/x) return
            end if
        end if

        result = x*y
        ok = .true.
    end subroutine checked_mul

    function gcd_positive(a, b) result(g)
        integer(int64), intent(in) :: a, b
        integer(int64)             :: g
        integer(int64) :: x, y, t

        x = a
        y = b
        do while (y /= 0_int64)
            t = mod(x, y)
            x = y
            y = t
        end do
        g = x
        if (g == 0_int64) g = 1_int64
    end function gcd_positive

end module fortsym_engine_native
