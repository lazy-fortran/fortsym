module fortsym_expr
    ! The expression handle users actually hold, and the operators that build it.
    !
    ! An expr_t is a node index plus the arena it belongs to. Both are small and
    ! copied by value, so expressions can be assigned, stored in arrays and
    ! returned from functions without any ownership question.
    !
    ! The arena travels with the expression rather than living in a module
    ! variable. That costs one pointer per handle and lets several independent
    ! problems be under construction at once. Only the arena-free constructors
    ! such as sym('x') read the current context (fortsym_context) to choose
    ! the arena of a new leaf.
    !
    ! Operators are not pure. Building an expression interns nodes, which
    ! mutates the arena through the pointer, and Fortran rightly forbids that in
    ! a pure procedure. The mutation is invisible -- interning the same
    ! expression twice returns the same index and changes nothing.
    !
    ! The operators evaluate exact numbers and nothing else: 2*3*x builds 6*x,
    ! x*1 builds x, x + 0 and x**1 build x and 2**3 builds 8. `x - x` still
    ! builds a sum, not zero. Deciding that a sum is zero is the engines' job,
    ! and keeping the two apart is what lets the frontend stay engine-agnostic.
    use, intrinsic :: iso_fortran_env, only: int32, int64, real64
    use fortsym_string, only: str_t, str, chars
    use fortsym_arena, only: arena_t, &
                             NK_CONST, NK_ADD, NK_MUL, NK_POW, NK_FUNC, &
                             NK_INT, NK_RAT, NK_BIG_INT, NK_BIG_RAT
    use fortsym_exact, only: exact_add, exact_mul, exact_pow
    use fortsym_context, only: current_arena
    use fortsym_string, only: indexed
    implicit none
    private

    integer, parameter :: int128 = selected_int_kind(38)

    !> An exact number: n/d while it fits int64, else `text`.
    type :: exact_value_t
        logical :: big = .false.
        integer(int64) :: n = 0_int64
        integer(int64) :: d = 1_int64
        type(str_t) :: text
    end type exact_value_t

    public :: expr_t
    public :: sym, num, rat, exact, real_expr, real_text_expr, algebraic_expr, &
        const, func, func_in
    public :: pi_expr, e_expr, i_expr, oo_expr, zoo_expr, nan_expr, partial
    public :: is_valid, same_arena
    public :: folded_sum, folded_product, folded_power
    public :: operator(+), operator(-), operator(*), operator(/), &
              operator(**), operator(==), operator(/=)
    public :: sin, cos, tan, asin, acos, atan, atan2, &
              sinh, cosh, tanh, asinh, acosh, atanh, &
              exp, log, sqrt, abs, erf, erfc, erfi, gamma, lambertw, riemann_zeta, &
              polylog, sine_integral, cosine_integral, exponential_integral, &
              logarithmic_integral, besselj, besseli, besselk, legendrep, legendreq, &
              elliptic_k, elliptic_e

    integer, parameter :: dp = real64

    !> A node in a particular arena. A default-initialised expr_t is invalid;
    !> is_valid distinguishes it from a real expression. The generation keeps
    !> handles from a cleared arena invalid after node indices are reused.
    type :: expr_t
        type(arena_t), pointer :: a => null()
        integer                :: id = 0
        integer(int64)         :: generation = 0_int64
    contains
        procedure :: kind => expr_kind
        procedure :: nargs => expr_nargs
        procedure :: arg => expr_arg
        procedure :: name => expr_name
        procedure :: int_value => expr_int_value
        procedure :: den_value => expr_den_value
        procedure :: real_value => expr_real_value
        procedure :: real_text => expr_real_text
        procedure :: algebraic_text => expr_algebraic_text
        procedure :: exact_text => expr_exact_text
        procedure :: node_count => expr_node_count
        procedure :: operation_count => expr_operation_count
    end type expr_t

    ! Each constructor exists with an explicit arena and without one; the
    ! arena-free form interns into the current context (fortsym_context).
    interface sym
        module procedure sym_in, sym_here, sym_element, sym_element2
    end interface sym

    interface num
        module procedure num_from_int32
        module procedure num_from_int64
        module procedure num_here_int32
        module procedure num_here_int64
    end interface num

    interface rat
        module procedure rat_in, rat_here_int32, rat_here_int64
    end interface rat

    interface real_expr
        module procedure real_in, real_here
    end interface real_expr

    interface pi_expr
        module procedure pi_in, pi_here
    end interface pi_expr

    interface i_expr
        module procedure i_in, i_here
    end interface i_expr

    interface oo_expr
        module procedure oo_in, oo_here
    end interface oo_expr

    interface zoo_expr
        module procedure zoo_in, zoo_here
    end interface zoo_expr

    interface func
        module procedure func_args, func_here
    end interface func

    interface operator(+)
        module procedure add_ee, add_ei, add_ie, add_er, add_re, plus_e
    end interface operator(+)

    interface operator(-)
        module procedure sub_ee, sub_ei, sub_ie, sub_er, sub_re, neg_e
    end interface operator(-)

    interface operator(*)
        module procedure mul_ee, mul_ei, mul_ie, mul_er, mul_re
    end interface operator(*)

    interface operator(/)
        module procedure div_ee, div_ei, div_ie, div_er, div_re
    end interface operator(/)

    interface operator(**)
        module procedure pow_ee, pow_ei, pow_er, pow_ie, pow_re
    end interface operator(**)

    interface operator(==)
        module procedure eq_ee
    end interface operator(==)

    interface operator(/=)
        module procedure ne_ee
    end interface operator(/=)

    ! Elementary functions, so that sin(x) reads the same whether x is a real or
    ! an expression.
    interface sin; module procedure fn_sin; end interface
    interface cos; module procedure fn_cos; end interface
    interface tan; module procedure fn_tan; end interface
    interface asin; module procedure fn_asin; end interface
    interface acos; module procedure fn_acos; end interface
    interface atan; module procedure fn_atan; end interface
    interface atan2; module procedure fn_atan2; end interface
    interface sinh; module procedure fn_sinh; end interface
    interface cosh; module procedure fn_cosh; end interface
    interface tanh; module procedure fn_tanh; end interface
    interface asinh; module procedure fn_asinh; end interface
    interface acosh; module procedure fn_acosh; end interface
    interface atanh; module procedure fn_atanh; end interface
    interface exp; module procedure fn_exp; end interface
    interface log; module procedure fn_log; end interface
    interface sqrt; module procedure fn_sqrt; end interface
    interface abs; module procedure fn_abs; end interface
    interface erf; module procedure fn_erf; end interface
    interface lambertw
        module procedure fn_lambertw
    end interface
    interface erfi; module procedure fn_erfi; end interface
    interface sine_integral; module procedure fn_si; end interface
    interface cosine_integral; module procedure fn_ci; end interface
    interface exponential_integral; module procedure fn_ei; end interface
    interface logarithmic_integral; module procedure fn_li; end interface
    interface riemann_zeta
        module procedure fn_zeta_e
        module procedure fn_zeta_i
    end interface
    interface polylog
        module procedure fn_polylog_ee
        module procedure fn_polylog_ie
    end interface
    interface erfc; module procedure fn_erfc; end interface
    interface gamma; module procedure fn_gamma; end interface
    interface elliptic_k; module procedure fn_elliptic_k; end interface
    interface elliptic_e; module procedure fn_elliptic_e; end interface
    interface besselj
        module procedure fn_besselj_ee
        module procedure fn_besselj_ie
    end interface
    interface besseli
        module procedure fn_besseli_ee
        module procedure fn_besseli_ie
    end interface
    interface besselk
        module procedure fn_besselk_ee
        module procedure fn_besselk_ie
    end interface
    interface legendrep
        module procedure fn_legendrep
    end interface
    interface legendreq
        module procedure fn_legendreq
    end interface

contains

    ! ------------------------------------------------------ constructors --

    function sym_in(a, name) result(e)
        type(arena_t), target, intent(inout) :: a
        character(*), intent(in)    :: name
        type(expr_t)                         :: e
        e%a => a
        e%id = a%sym(name)
        e%generation = a%generation_value()
    end function sym_in

    function sym_here(name) result(e)
        character(*), intent(in) :: name
        type(expr_t)             :: e
        e = sym_in(current_arena(), name)
    end function sym_here

    !> The array element name(i) as a symbol, such as x(2).
    function sym_element(name, i) result(e)
        character(*), intent(in) :: name
        integer, intent(in)      :: i
        type(expr_t)             :: e
        e = sym_in(current_arena(), indexed(name, i))
    end function sym_element

    !> The array element name(i, j) as a symbol, such as a(1, 2).
    function sym_element2(name, i, j) result(e)
        character(*), intent(in) :: name
        integer, intent(in)      :: i, j
        type(expr_t)             :: e
        e = sym_in(current_arena(), indexed(name, i, j))
    end function sym_element2

    function num_from_int32(a, value) result(e)
        type(arena_t), target, intent(inout) :: a
        integer(int32), intent(in)    :: value
        type(expr_t)                         :: e
        e%a => a
        e%id = a%int(int(value, int64))
        e%generation = a%generation_value()
    end function num_from_int32

    function num_from_int64(a, value) result(e)
        type(arena_t), target, intent(inout) :: a
        integer(int64), intent(in)    :: value
        type(expr_t)                         :: e
        e%a => a
        e%id = a%int(value)
        e%generation = a%generation_value()
    end function num_from_int64

    function num_here_int32(value) result(e)
        integer(int32), intent(in) :: value
        type(expr_t)               :: e
        e = num_from_int32(current_arena(), value)
    end function num_here_int32

    function num_here_int64(value) result(e)
        integer(int64), intent(in) :: value
        type(expr_t)               :: e
        e = num_from_int64(current_arena(), value)
    end function num_here_int64

    !> An exact rational. Kept exact rather than converted to a real, because a
    !> generated kernel must emit 1/3 as a division of typed literals, not as a
    !> rounded decimal.
    function rat_in(a, numer, denom) result(e)
        type(arena_t), target, intent(inout) :: a
        integer(int64), intent(in)    :: numer, denom
        type(expr_t)                         :: e
        e%a => a
        e%id = a%rat(numer, denom)
        e%generation = a%generation_value()
    end function rat_in

    function rat_here_int32(numer, denom) result(e)
        integer(int32), intent(in) :: numer, denom
        type(expr_t)               :: e
        e = rat_in(current_arena(), int(numer, int64), int(denom, int64))
    end function rat_here_int32

    function rat_here_int64(numer, denom) result(e)
        integer(int64), intent(in) :: numer, denom
        type(expr_t)               :: e
        e = rat_in(current_arena(), numer, denom)
    end function rat_here_int64

    !> Arbitrary-precision exact integer or rational. The
    !> canonical FLINT value is interned; invalid input returns
    !> an invalid expression and reports ok=.false. when asked.
    function exact(a, value, ok) result(e)
        type(arena_t), target, intent(inout) :: a
        character(*), intent(in)    :: value
        logical, intent(out), optional       :: ok
        type(expr_t)                         :: e
        logical :: valid
        integer :: id

        id = a%exact(value, valid)
        if (present(ok)) ok = valid
        if (.not. valid) return
        e%a => a
        e%id = id
        e%generation = a%generation_value()
    end function exact

    function real_in(a, value) result(e)
        type(arena_t), target, intent(inout) :: a
        real(dp), intent(in)    :: value
        type(expr_t)                         :: e
        e%a => a
        e%id = a%real(value)
        e%generation = a%generation_value()
    end function real_in

    function real_here(value) result(e)
        real(dp), intent(in) :: value
        type(expr_t)         :: e
        e = real_in(current_arena(), value)
    end function real_here

    function real_text_expr(a, value, ok) result(e)
        type(arena_t), target, intent(inout) :: a
        character(*), intent(in)    :: value
        logical,      intent(out)   :: ok
        type(expr_t)                         :: e
        e%a => a
        e%id = a%real_text(value, ok)
        e%generation = a%generation_value()
        if (.not. ok) nullify(e%a)
    end function real_text_expr

    !> An exact algebraic value in canonical FLINT qqbar1 form. The payload is
    !> retained as an arena atom and is never projected through real64.
    function algebraic_expr(a, value, ok) result(e)
        type(arena_t), target, intent(inout) :: a
        character(*), intent(in)    :: value
        logical,      intent(out)   :: ok
        type(expr_t)                         :: e

        e%a => a
        e%id = a%algebraic(value, ok)
        e%generation = a%generation_value()
        if (.not. ok) nullify(e%a)
    end function algebraic_expr

    function const(a, name) result(e)
        type(arena_t), target, intent(inout) :: a
        character(*), intent(in)    :: name
        type(expr_t)                         :: e
        e%a => a
        e%id = a%const(name)
        e%generation = a%generation_value()
    end function const

    function pi_in(a) result(e)
        type(arena_t), target, intent(inout) :: a
        type(expr_t)                         :: e
        e = const(a, "pi")
    end function pi_in

    function pi_here() result(e)
        type(expr_t) :: e
        e = const(current_arena(), "pi")
    end function pi_here

    function e_expr(a) result(e)
        type(arena_t), target, intent(inout) :: a
        type(expr_t)                         :: e
        e = const(a, "e")
    end function e_expr

    function i_in(a) result(e)
        type(arena_t), target, intent(inout) :: a
        type(expr_t)                         :: e
        e = const(a, "i")
    end function i_in

    function i_here() result(e)
        type(expr_t) :: e
        e = const(current_arena(), "i")
    end function i_here

    !> Positive infinity as a structural sentinel. It is deliberately not a
    !> real literal: finite numeric evaluation, arithmetic, and real-kernel
    !> emission must reject it until their domain rules are implemented.
    function oo_in(a) result(e)
        type(arena_t), target, intent(inout) :: a
        type(expr_t)                         :: e
        e = const(a, "oo")
    end function oo_in

    function oo_here() result(e)
        type(expr_t) :: e
        e = const(current_arena(), "oo")
    end function oo_here

    !> Complex infinity as a structural sentinel. It is deliberately not a
    !> numeric value: finite evaluation, arithmetic, and real-kernel emission
    !> must reject it until their domain rules are implemented.
    function zoo_here() result(e)
        type(expr_t) :: e
        e = const(current_arena(), "zoo")
    end function zoo_here

    function zoo_in(a) result(e)
        type(arena_t), target, intent(inout) :: a
        type(expr_t)                         :: e
        e = const(a, "zoo")
    end function zoo_in

    !> Undefined/NaN as a structural sentinel. It is deliberately not a
    !> floating NaN: numerical evaluation and finite kernel emission must
    !> reject it until operation-specific domain rules are implemented.
    function nan_expr(a) result(e)
        type(arena_t), target, intent(inout) :: a
        type(expr_t)                         :: e
        e = const(a, "nan")
    end function nan_expr

    !> Application of a named function to a list of arguments. The general form
    !> behind every elementary function below, and the way a caller reaches a
    !> function fortsym has no named wrapper for.
    function func_args(name, fargs) result(e)
        character(*), intent(in) :: name
        type(expr_t), intent(in) :: fargs(:)
        type(expr_t)             :: e
        integer, allocatable :: ids(:)
        integer :: k

        if (size(fargs) == 0) then
            e = func_in(current_arena(), name)
            return
        end if
        allocate (ids(size(fargs)))
        do k = 1, size(fargs)
            ids(k) = fargs(k)%id
        end do
        e%a => fargs(1)%a
        e%id = fargs(1)%a%func(name, ids)
        e%generation = fargs(1)%generation
    end function func_args

    !> A function of no arguments in the current context, such as a
    !> kernel input mu that is bound to a member.
    function func_here(name) result(e)
        character(*), intent(in) :: name
        type(expr_t)             :: e
        e = func_in(current_arena(), name)
    end function func_here

    !> Application with no arguments, such as the empty list {}.
    !>
    !> Needs the arena passed explicitly: func() takes it from its first
    !> argument, and with no arguments there is nothing to take it from --
    !> which dereferenced a null pointer rather than reporting anything.
    function func_in(a, name) result(e)
        type(arena_t), target, intent(inout) :: a
        character(*),          intent(in)    :: name
        type(expr_t)                         :: e
        integer :: ids(0)

        e%a => a
        e%id = a%func(name, ids)
        e%generation = a%generation_value()
    end function func_in

    !> A first-order partial-derivative node for an expression and coordinate.
    !>
    !> The node keeps the operator visible to printers and consumers. It does
    !> not claim that the coordinate is a symbol or that the operand is an
    !> applied function. Those decisions belong to the caller's derivation.
    function partial(expression, coordinate) result(e)
        type(expr_t), intent(in) :: expression, coordinate
        type(expr_t)              :: e
        integer                   :: args(2)

        args(1) = expression%id
        args(2) = coordinate%id
        e%a => expression%a
        e%id = expression%a%func("partial", args)
        e%generation = expression%generation
    end function partial

    ! ---------------------------------------------------------- predicates --

    pure function is_valid(e) result(yes)
        type(expr_t), intent(in) :: e
        logical                  :: yes
        yes = .false.
        if (.not. associated(e%a)) return
        if (e%id <= 0 .or. e%id > e%a%size()) return
        yes = e%generation == e%a%generation_value()
    end function is_valid

    !> Two expressions can only be combined when they live in the same arena;
    !> node indices from different arenas are unrelated integers.
    pure function same_arena(x, y) result(yes)
        type(expr_t), intent(in) :: x, y
        logical                  :: yes
        yes = associated(x%a, y%a)
    end function same_arena

    ! ----------------------------------------------------------- accessors --

    function expr_kind(self) result(k)
        class(expr_t), intent(in) :: self
        integer                   :: k
        k = self%a%kind_of(self%id)
    end function expr_kind

    function expr_nargs(self) result(n)
        class(expr_t), intent(in) :: self
        integer                   :: n
        n = self%a%nargs_of(self%id)
    end function expr_nargs

    function expr_arg(self, k) result(e)
        class(expr_t), intent(in) :: self
        integer, intent(in) :: k
        type(expr_t)              :: e
        e%a => self%a
        e%id = self%a%arg_of(self%id, k)
        e%generation = self%generation
    end function expr_arg

    function expr_name(self) result(s)
        class(expr_t), intent(in) :: self
        type(str_t)               :: s
        s = self%a%name_of(self%id)
    end function expr_name

    function expr_int_value(self) result(v)
        class(expr_t), intent(in) :: self
        integer(int64)            :: v
        v = self%a%num_of(self%id)
    end function expr_int_value

    function expr_den_value(self) result(v)
        class(expr_t), intent(in) :: self
        integer(int64)            :: v
        v = self%a%den_of(self%id)
    end function expr_den_value

    function expr_real_value(self) result(v)
        class(expr_t), intent(in) :: self
        real(dp)                  :: v
        v = self%a%real_of(self%id)
    end function expr_real_value

    function expr_real_text(self) result(s)
        class(expr_t), intent(in) :: self
        type(str_t)               :: s
        s = self%a%real_text_of(self%id)
    end function expr_real_text

    function expr_algebraic_text(self) result(s)
        class(expr_t), intent(in) :: self
        type(str_t)               :: s
        s = self%a%algebraic_text_of(self%id)
    end function expr_algebraic_text

    function expr_exact_text(self) result(s)
        class(expr_t), intent(in) :: self
        type(str_t)               :: s
        s = self%a%exact_text_of(self%id)
    end function expr_exact_text

    !> Distinct nodes reachable from this expression. Shared subtrees count
    !> once, so this measures the work a kernel does rather than how the
    !> expression happens to be written.
    function expr_node_count(self) result(n)
        class(expr_t), intent(in) :: self
        integer                   :: n
        n = self%a%node_count(self%id)
    end function expr_node_count

    !> SymPy-compatible operation occurrences in the expression tree. Shared
    !> arena nodes are counted once for each occurrence in this expression.
    function expr_operation_count(self) result(n)
        class(expr_t), intent(in) :: self
        integer                   :: n
        n = self%a%operation_count(self%id)
    end function expr_operation_count

    ! ----------------------------------------------------------- operators --

    !> Equality is index identity, which hash-consing makes exact for structure:
    !> equal indices mean the same expression tree. It is *not* mathematical
    !> equality -- `x + x` and `2*x` are different structures. Deciding those
    !> equal is what the zero test is for.
    pure elemental function eq_ee(x, y) result(yes)
        type(expr_t), intent(in) :: x, y
        logical                  :: yes
        yes = is_valid(x) .and. is_valid(y) .and. same_arena(x, y) .and. &
            x%id == y%id
    end function eq_ee

    pure elemental function ne_ee(x, y) result(yes)
        type(expr_t), intent(in) :: x, y
        logical                  :: yes
        yes = .not. eq_ee(x, y)
    end function ne_ee

    impure elemental function add_ee(x, y) result(e)
        type(expr_t), intent(in) :: x, y
        type(expr_t)             :: e
        e%a => x%a
        e%id = folded(x%a, [x%id, y%id], NK_ADD)
        e%generation = x%generation
    end function add_ee

    impure elemental function plus_e(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = x
    end function plus_e

    !> Subtraction is addition of a negation; there is no separate node kind, so
    !> `a - b` and `a + (-1)*b` intern alike and no printer has to handle two
    !> shapes for one operation.
    impure elemental function sub_ee(x, y) result(e)
        type(expr_t), intent(in) :: x, y
        type(expr_t)             :: e
        e = add_ee(x, neg_e(y))
    end function sub_ee

    impure elemental function neg_e(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e%a => x%a
        e%id = folded(x%a, [x%a%int(-1_int64), x%id], NK_MUL)
        e%generation = x%generation
    end function neg_e

    !> The sum or product (`kind`) of `operands` with their exact numbers
    !> folded into one. A sum drops a zero and a product a one. A factor zero
    !> stays, because the other factors may be infinite.
    !> The node ids the operators build for a sum, product or power, for code
    !> that rebuilds expressions from node ids.
    integer function folded_sum(a, operands)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: operands(:)

        folded_sum = folded(a, operands, NK_ADD)
    end function folded_sum

    integer function folded_product(a, operands)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: operands(:)

        folded_product = folded(a, operands, NK_MUL)
    end function folded_product

    integer function folded_power(a, base, exponent)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: base, exponent

        folded_power = folded_pow(a, base, exponent)
    end function folded_power

    function folded(a, operands, kind) result(id)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: operands(:), kind
        integer :: id
        integer, allocatable :: flat(:), kept(:)
        integer :: k, j, n, count
        type(exact_value_t) :: total
        logical :: numbers, ok

        count = 0
        do k = 1, size(operands)
            if (a%kind_of(operands(k)) == kind) then
                count = count + a%nargs_of(operands(k))
            else
                count = count + 1
            end if
        end do
        allocate (flat(count), kept(count))
        n = 0
        do k = 1, size(operands)
            if (a%kind_of(operands(k)) == kind) then
                do j = 1, a%nargs_of(operands(k))
                    n = n + 1
                    flat(n) = a%arg_of(operands(k), j)
                end do
            else
                n = n + 1
                flat(n) = operands(k)
            end if
        end do
        numbers = .false.
        n = 0
        do k = 1, count
            if (.not. is_exact_number(a, flat(k))) then
                n = n + 1
                kept(n) = flat(k)
            else if (.not. numbers) then
                total = exact_value(a, flat(k))
                numbers = .true.
            else
                call combine(a, total, flat(k), kind == NK_MUL)
            end if
        end do
        ! The identity of the operation is dropped unless nothing else is left.
        if (numbers .and. (n == 0 .or. &
                .not. is_value(total, merge(1_int64, 0_int64, kind == NK_MUL)))) then
            n = n + 1
            kept(n) = number_node(a, total, ok)
            ! A number beyond the arena's exact limit stays unfolded.
            if (.not. ok) then
                id = unfolded(a, operands, kind)
                return
            end if
        end if
        if (n == 0) then
            id = a%int(merge(1_int64, 0_int64, kind == NK_MUL))
        else if (n == 1) then
            id = kept(1)
        else if (kind == NK_MUL) then
            id = a%mul(kept(:n))
        else
            id = a%add(kept(:n))
        end if
    end function folded

    !> `base**exponent` with an exponent of one or zero, a base of one to an
    !> exact power and an exact number to a small integer power evaluated.
    function folded_pow(a, base, exponent) result(id)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: base, exponent
        integer :: id
        type(str_t) :: value
        integer(int64) :: n
        logical :: ok

        id = 0
        if (a%kind_of(exponent) == NK_INT) then
            n = a%num_of(exponent)
            if (n == 1_int64) then
                id = base
            else if (n == 0_int64) then
                id = a%int(1_int64)
            else if (is_exact_number(a, base) .and. abs(n) <= 64_int64) then
                if (.not. (n < 0_int64 .and. chars(a%exact_text_of(base)) == "0")) then
                    value = exact_pow(chars(a%exact_text_of(base)), n, ok)
                    if (ok) id = a%exact(chars(value), ok)
                    if (.not. ok) id = 0
                end if
            end if
        end if
        if (id /= 0) return
        ! 1**oo is undefined, so only an exact exponent leaves the one.
        if (a%kind_of(base) == NK_INT .and. is_exact_number(a, exponent)) then
            if (a%num_of(base) == 1_int64) then
                id = base
                return
            end if
        end if
        id = a%pow(base, exponent)
    end function folded_pow

    logical function is_exact_number(a, id)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id

        select case (a%kind_of(id))
        case (NK_INT, NK_RAT, NK_BIG_INT, NK_BIG_RAT)
            is_exact_number = .true.
        case default
            is_exact_number = .false.
        end select
    end function is_exact_number

    integer function unfolded(a, operands, kind) result(id)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: operands(:), kind

        if (kind == NK_MUL) then
            id = a%mul(operands)
        else
            id = a%add(operands)
        end if
    end function unfolded

    !> An exact number, as a rational of int64 while it fits and as exact text
    !> once it does not.
    function exact_value(a, id) result(v)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        type(exact_value_t) :: v

        select case (a%kind_of(id))
        case (NK_INT, NK_RAT)
            v%n = a%num_of(id)
            v%d = a%den_of(id)
        case default
            v%big = .true.
            v%text = a%exact_text_of(id)
        end select
    end function exact_value

    !> total = total + x, or total*x when `multiply`.
    subroutine combine(a, total, id, multiply)
        type(arena_t), intent(in) :: a
        type(exact_value_t), intent(inout) :: total
        integer, intent(in) :: id
        logical, intent(in) :: multiply
        type(exact_value_t) :: x
        integer(int128) :: n, d, g
        logical :: ok

        x = exact_value(a, id)
        if (.not. (total%big .or. x%big)) then
            if (multiply) then
                n = int(total%n, int128)*x%n
                d = int(total%d, int128)*x%d
            else
                n = int(total%n, int128)*x%d + int(x%n, int128)*total%d
                d = int(total%d, int128)*x%d
            end if
            g = gcd128(abs(n), d)
            if (g > 1) then
                n = n/g
                d = d/g
            end if
            if (abs(n) <= huge(0_int64) .and. d <= huge(0_int64)) then
                total%n = int(n, int64)
                total%d = int(d, int64)
                return
            end if
        end if
        if (multiply) then
            total%text = exact_mul(text_of(total), text_of(x), ok)
        else
            total%text = exact_add(text_of(total), text_of(x), ok)
        end if
        ! The arena then refuses the text, and the operands stay unfolded.
        if (.not. ok) total%text = str("")
        total%big = .true.
    end subroutine combine

    function text_of(v) result(text)
        type(exact_value_t), intent(in) :: v
        character(:), allocatable :: text
        character(24) :: n, d

        if (v%big) then
            text = chars(v%text)
            return
        end if
        write (n, '(i0)') v%n
        if (v%d == 1_int64) then
            text = trim(n)
        else
            write (d, '(i0)') v%d
            text = trim(n)//"/"//trim(d)
        end if
    end function text_of

    logical function is_value(v, n)
        type(exact_value_t), intent(in) :: v
        integer(int64), intent(in) :: n

        if (v%big) then
            is_value = chars(v%text) == text_of(exact_value_t(n=n))
        else
            is_value = v%d == 1_int64 .and. v%n == n
        end if
    end function is_value

    integer function number_node(a, v, ok) result(id)
        type(arena_t), intent(inout) :: a
        type(exact_value_t), intent(in) :: v
        logical, intent(out) :: ok

        ok = .true.
        if (v%big) then
            id = a%exact(chars(v%text), ok)
        else if (v%d == 1_int64) then
            id = a%int(v%n)
        else
            id = a%rat(v%n, v%d)
        end if
    end function number_node

    pure function gcd128(x, y) result(g)
        integer(int128), intent(in) :: x, y
        integer(int128) :: g, r, b

        g = x
        b = y
        do while (b /= 0)
            r = mod(g, b)
            g = b
            b = r
        end do
        if (g == 0) g = 1
    end function gcd128

    impure elemental function mul_ee(x, y) result(e)
        type(expr_t), intent(in) :: x, y
        type(expr_t)             :: e
        e%a => x%a
        e%id = folded(x%a, [x%id, y%id], NK_MUL)
        e%generation = x%generation
    end function mul_ee

    !> Division is multiplication by a reciprocal power, for the same reason
    !> subtraction is addition of a negation.
    impure elemental function div_ee(x, y) result(e)
        type(expr_t), intent(in) :: x, y
        type(expr_t)             :: e
        e%a => x%a
        e%id = folded(x%a, [x%id, folded_pow(x%a, y%id, x%a%int(-1_int64))], NK_MUL)
        e%generation = x%generation
    end function div_ee

    impure elemental function pow_ee(x, y) result(e)
        type(expr_t), intent(in) :: x, y
        type(expr_t)             :: e
        e%a => x%a
        e%id = folded_pow(x%a, x%id, y%id)
        e%generation = x%generation
    end function pow_ee

    ! Mixed-type forms, so a literal can appear on either side of an operator
    ! without the caller wrapping it. Each lifts the literal into the arena the
    ! expression already belongs to.

    function lift_int(a, v) result(e)
        type(arena_t), target, intent(inout) :: a
        integer, intent(in)    :: v
        type(expr_t)                         :: e
        e%a => a
        e%id = a%int(int(v, int64))
        e%generation = a%generation_value()
    end function lift_int

    function lift_real(a, v) result(e)
        type(arena_t), target, intent(inout) :: a
        real(dp), intent(in)    :: v
        type(expr_t)                         :: e
        e%a => a
        e%id = a%real(v)
        e%generation = a%generation_value()
    end function lift_real

    impure elemental function add_ei(x, v) result(e)
        type(expr_t), intent(in) :: x
        integer, intent(in) :: v
        type(expr_t)             :: e
        e = add_ee(x, lift_int(x%a, v))
    end function add_ei

    impure elemental function add_ie(v, x) result(e)
        integer, intent(in) :: v
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = add_ee(lift_int(x%a, v), x)
    end function add_ie

    impure elemental function add_er(x, v) result(e)
        type(expr_t), intent(in) :: x
        real(dp), intent(in) :: v
        type(expr_t)             :: e
        e = add_ee(x, lift_real(x%a, v))
    end function add_er

    impure elemental function add_re(v, x) result(e)
        real(dp), intent(in) :: v
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = add_ee(lift_real(x%a, v), x)
    end function add_re

    impure elemental function sub_ei(x, v) result(e)
        type(expr_t), intent(in) :: x
        integer, intent(in) :: v
        type(expr_t)             :: e
        e = sub_ee(x, lift_int(x%a, v))
    end function sub_ei

    impure elemental function sub_ie(v, x) result(e)
        integer, intent(in) :: v
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = sub_ee(lift_int(x%a, v), x)
    end function sub_ie

    impure elemental function sub_er(x, v) result(e)
        type(expr_t), intent(in) :: x
        real(dp), intent(in) :: v
        type(expr_t)             :: e
        e = sub_ee(x, lift_real(x%a, v))
    end function sub_er

    impure elemental function sub_re(v, x) result(e)
        real(dp), intent(in) :: v
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = sub_ee(lift_real(x%a, v), x)
    end function sub_re

    impure elemental function mul_ei(x, v) result(e)
        type(expr_t), intent(in) :: x
        integer, intent(in) :: v
        type(expr_t)             :: e
        e = mul_ee(x, lift_int(x%a, v))
    end function mul_ei

    impure elemental function mul_ie(v, x) result(e)
        integer, intent(in) :: v
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = mul_ee(lift_int(x%a, v), x)
    end function mul_ie

    impure elemental function mul_er(x, v) result(e)
        type(expr_t), intent(in) :: x
        real(dp), intent(in) :: v
        type(expr_t)             :: e
        e = mul_ee(x, lift_real(x%a, v))
    end function mul_er

    impure elemental function mul_re(v, x) result(e)
        real(dp), intent(in) :: v
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = mul_ee(lift_real(x%a, v), x)
    end function mul_re

    impure elemental function div_ei(x, v) result(e)
        type(expr_t), intent(in) :: x
        integer, intent(in) :: v
        type(expr_t)             :: e
        e = div_ee(x, lift_int(x%a, v))
    end function div_ei

    impure elemental function div_ie(v, x) result(e)
        integer, intent(in) :: v
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = div_ee(lift_int(x%a, v), x)
    end function div_ie

    impure elemental function div_er(x, v) result(e)
        type(expr_t), intent(in) :: x
        real(dp), intent(in) :: v
        type(expr_t)             :: e
        e = div_ee(x, lift_real(x%a, v))
    end function div_er

    impure elemental function div_re(v, x) result(e)
        real(dp), intent(in) :: v
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = div_ee(lift_real(x%a, v), x)
    end function div_re

    impure elemental function pow_ei(x, v) result(e)
        type(expr_t), intent(in) :: x
        integer, intent(in) :: v
        type(expr_t)             :: e
        e = pow_ee(x, lift_int(x%a, v))
    end function pow_ei

    !> v**x for an integer base, as 2**k.
    impure elemental function pow_ie(v, x) result(e)
        integer, intent(in) :: v
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = pow_ee(lift_int(x%a, v), x)
    end function pow_ie

    impure elemental function pow_re(v, x) result(e)
        real(dp), intent(in) :: v
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = pow_ee(lift_real(x%a, v), x)
    end function pow_re

    impure elemental function pow_er(x, v) result(e)
        type(expr_t), intent(in) :: x
        real(dp), intent(in) :: v
        type(expr_t)             :: e
        e = pow_ee(x, lift_real(x%a, v))
    end function pow_er

    ! ------------------------------------------------ elementary functions --

    function apply1(name, x) result(e)
        character(*), intent(in) :: name
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        integer :: one(1)
        one(1) = x%id
        e%a => x%a
        e%id = x%a%func(name, one)
        e%generation = x%generation
    end function apply1

    impure elemental function fn_sin(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("sin", x)
    end function fn_sin

    impure elemental function fn_cos(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("cos", x)
    end function fn_cos

    impure elemental function fn_tan(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("tan", x)
    end function fn_tan

    impure elemental function fn_asin(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("asin", x)
    end function fn_asin

    impure elemental function fn_acos(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("acos", x)
    end function fn_acos

    impure elemental function fn_atan(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("atan", x)
    end function fn_atan

    !> Two-argument arctangent. The argument order is atan2(y, x) as in Fortran
    !> and C; getting it backwards is a classic generated-code bug, so the order
    !> is fixed here once and every dialect printer inherits it.
    impure elemental function fn_atan2(y, x) result(e)
        type(expr_t), intent(in) :: y, x
        type(expr_t)             :: e
        integer :: pair(2)
        pair(1) = y%id
        pair(2) = x%id
        e%a => y%a
        e%id = y%a%func("atan2", pair)
        e%generation = y%generation
    end function fn_atan2

    impure elemental function fn_sinh(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("sinh", x)
    end function fn_sinh

    impure elemental function fn_cosh(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("cosh", x)
    end function fn_cosh

    impure elemental function fn_tanh(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("tanh", x)
    end function fn_tanh

    impure elemental function fn_asinh(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("asinh", x)
    end function fn_asinh

    impure elemental function fn_acosh(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("acosh", x)
    end function fn_acosh

    impure elemental function fn_atanh(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("atanh", x)
    end function fn_atanh

    impure elemental function fn_exp(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("exp", x)
    end function fn_exp

    impure elemental function fn_log(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("log", x)
    end function fn_log

    impure elemental function fn_sqrt(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("sqrt", x)
    end function fn_sqrt

    impure elemental function fn_abs(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("abs", x)
    end function fn_abs

    impure elemental function fn_erf(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("erf", x)
    end function fn_erf

    !> The principal branch W0 of the Lambert W function, W(x)*exp(W(x)) = x.
    impure elemental function fn_lambertw(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("LambertW", x)
    end function fn_lambertw

    !> Imaginary error function erfi(x) = -i erf(i x).
    impure elemental function fn_erfi(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("erfi", x)
    end function fn_erfi

    !> Sine integral Si(x) = integral_0^x sin(t)/t dt.
    impure elemental function fn_si(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("Si", x)
    end function fn_si

    !> Cosine integral Ci(x) = gamma + log(x) + integral_0^x (cos(t) - 1)/t dt.
    impure elemental function fn_ci(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("Ci", x)
    end function fn_ci

    !> Exponential integral Ei(x), the principal value of integral exp(t)/t
    !> from -oo to x.
    impure elemental function fn_ei(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("Ei", x)
    end function fn_ei

    !> Logarithmic integral li(x) = Ei(log(x)).
    impure elemental function fn_li(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("li", x)
    end function fn_li

    !> Riemann zeta function zeta(s). The head is "zeta", as in SymPy.
    impure elemental function fn_zeta_e(s) result(e)
        type(expr_t), intent(in) :: s
        type(expr_t)             :: e
        e = apply1("zeta", s)
    end function fn_zeta_e

    function fn_zeta_i(s) result(e)
        integer, intent(in) :: s
        type(expr_t)        :: e
        e = apply1("zeta", num(s))
    end function fn_zeta_i

    !> Polylogarithm Li_s(z) = sum_{k>=1} z**k/k**s.
    function fn_polylog_ee(s, z) result(e)
        type(expr_t), intent(in) :: s, z
        type(expr_t)             :: e
        type(expr_t) :: args(2)
        args(1) = s
        args(2) = z
        e = func("polylog", args)
    end function fn_polylog_ee

    function fn_polylog_ie(s, z) result(e)
        integer, intent(in) :: s
        type(expr_t), intent(in) :: z
        type(expr_t)             :: e
        e = polylog(num(z%a, s), z)
    end function fn_polylog_ie

    impure elemental function fn_erfc(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("erfc", x)
    end function fn_erfc

    impure elemental function fn_gamma(x) result(e)
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = apply1("gamma", x)
    end function fn_gamma

    !> Complete elliptic integral of the first kind K(m) in the parameter
    !> convention m = k**2 (DLMF 19.2.8 with k**2 = m), as in SymPy
    !> elliptic_k and fortnum ellip_k.
    impure elemental function fn_elliptic_k(m) result(e)
        type(expr_t), intent(in) :: m
        type(expr_t)             :: e
        e = apply1("elliptic_k", m)
    end function fn_elliptic_k

    !> Complete elliptic integral of the second kind E(m), m = k**2.
    impure elemental function fn_elliptic_e(m) result(e)
        type(expr_t), intent(in) :: m
        type(expr_t)             :: e
        e = apply1("elliptic_e", m)
    end function fn_elliptic_e

    !> Bessel function of the first kind J_order(x).
    function fn_besselj_ee(order, x) result(e)
        type(expr_t), intent(in) :: order, x
        type(expr_t)             :: e
        type(expr_t) :: args(2)
        args(1) = order
        args(2) = x
        e = func("besselj", args)
    end function fn_besselj_ee

    function fn_besselj_ie(order, x) result(e)
        integer, intent(in) :: order
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = besselj(num(x%a, order), x)
    end function fn_besselj_ie

    !> Modified Bessel function of the first kind I_order(x).
    function fn_besseli_ee(order, x) result(e)
        type(expr_t), intent(in) :: order, x
        type(expr_t)             :: e
        type(expr_t) :: args(2)
        args(1) = order
        args(2) = x
        e = func("besseli", args)
    end function fn_besseli_ee

    function fn_besseli_ie(order, x) result(e)
        integer, intent(in) :: order
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = besseli(num(x%a, order), x)
    end function fn_besseli_ie

    !> Modified Bessel function of the second kind K_order(x).
    function fn_besselk_ee(order, x) result(e)
        type(expr_t), intent(in) :: order, x
        type(expr_t)             :: e
        type(expr_t) :: args(2)
        args(1) = order
        args(2) = x
        e = func("besselk", args)
    end function fn_besselk_ee

    function fn_besselk_ie(order, x) result(e)
        integer, intent(in) :: order
        type(expr_t), intent(in) :: x
        type(expr_t)             :: e
        e = besselk(num(x%a, order), x)
    end function fn_besselk_ie

    !> Associated Legendre function P_degree^order(x).
    function fn_legendrep(degree, order, x) result(e)
        type(expr_t), intent(in) :: degree, order, x
        type(expr_t)             :: e
        type(expr_t) :: args(3)
        args(1) = degree
        args(2) = order
        args(3) = x
        e = func("legendrep", args)
    end function fn_legendrep

    !> Hobson associated Legendre function Q_degree^order(x).
    function fn_legendreq(degree, order, x) result(e)
        type(expr_t), intent(in) :: degree, order, x
        type(expr_t)             :: e
        type(expr_t) :: args(3)
        args(1) = degree
        args(2) = order
        args(3) = x
        e = func("legendreq", args)
    end function fn_legendreq

end module fortsym_expr
