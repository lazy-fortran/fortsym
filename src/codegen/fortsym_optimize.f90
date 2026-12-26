!> Straight-line program with few operations for a set of expressions.
!>
!> Hash-consing alone shares a subexpression only when it is a whole node. In
!> a*b*c and a*b*d, in a - b and b - a, and in 1/(a*b) and 1/a it finds
!> nothing. This module holds the expressions as sums, products and
!> reciprocals whose rational coefficients sit on the edges, so that a value,
!> its negative and its multiples are one node, and lowers the number of
!> operations by four rewrites:
!>
!> - a factor common to several terms of a sum is taken out of them, preferring
!>   a cofactor that exists already;
!> - a product of two factors that occurs in several products is computed once;
!> - a sum of two terms that occurs, up to a factor, in several sums likewise;
!> - a reciprocal of a product is a product of the reciprocals of its factors
!>   when these are needed anyway.
!>
!> Each rewrite is applied where it saves operations, the most frequent first.
!> This greedy search need not reach the minimum, so several orders of the
!> rewrites are tried and the cheapest program is returned, the unchanged
!> expressions among them.
!>
!> The value is kept up to rounding. A reciprocal is split but never formed
!> from a larger one, 1/a = b/(a*b), which would be singular where b vanishes.
!> A sum written inside a sum, s - (b - a), stays one: with a small s and
!> large, nearly equal a and b, the sum of the three loses the value.
module fortsym_optimize
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortsym_string, only: str, chars
    use fortsym_arena, only: arena_t, NK_INT, NK_RAT, NK_REAL, NK_ADD, NK_MUL, NK_POW, &
        NK_FUNC, NK_SYM
    use fortsym_expr, only: expr_t
    implicit none
    private

    public :: program_t, optimize_program, program_cost

    !> definitions(k) is assigned to the symbol node symbols(k); it reads
    !> symbols 1..k-1 only. Definitions 1..root_end(j) are all those the roots
    !> 1..j need. `ok` is false when the expressions cannot be represented, and
    !> the caller then emits them as they are.
    type :: program_t
        logical :: ok = .false.
        integer, allocatable :: symbols(:), definitions(:), root_end(:)
        type(expr_t), allocatable :: roots(:)
        !> Additions and multiplications count one each, a division ten, a
        !> function call thirty.
        integer :: cost = 0
    end type program_t

    integer, parameter :: dp = real64
    integer, parameter :: ONE = 0
    integer, parameter :: LEAF = 1, CALL_OF = 2, SUM_OF = 3, PRODUCT_OF = 4, &
        RECIPROCAL = 5, SCALED = 6
    integer, parameter :: DIVISION_COST = 10, CALL_COST = 30
    integer(int64), parameter :: LARGEST = 2_int64**31
    !> Orders of the rewrites tried: F factor sums, P share products, S share sums.
    character(3), parameter :: ORDERS(5) = ["FPS", "FSP", "PFS", "SFP", "PS "]

    !> Denominators as they are, their parts not yet inverted, or every factor
    !> inverted on its own.
    integer, parameter :: SPLIT_WHOLE = 1, SPLIT_PARTS = 2, SPLIT_ATOMS = 3

    !> p/q*x with x > 0 real, so that rational coefficients stay exact.
    type :: coef_t
        integer(int64) :: p = 1, q = 1
        real(dp) :: x = 1.0_dp
    end type coef_t

    !> Coefficient times value v; v = ONE is the number itself.
    type :: edge_t
        type(coef_t) :: c
        integer :: v = ONE
    end type edge_t

    !> A sum has terms e, a product factors e(:)%v to the powers n, a
    !> reciprocal the base e(1), a call the arguments e.
    type :: value_t
        integer :: kind = LEAF
        integer :: id = 0
        logical :: shareable = .true.
        !> A sum that the expressions hold inside another one.
        logical :: grouped = .false.
        type(edge_t), allocatable :: e(:)
        integer, allocatable :: n(:)
    end type value_t

    type :: graph_t
        type(value_t), allocatable :: v(:)
        integer :: n = 0
        integer, allocatable :: slots(:)
        type(edge_t), allocatable :: roots(:)
        logical :: ok = .true.
    end type graph_t

    !> Counts of three-integer keys in order of first appearance.
    type :: tally_t
        integer(int64), allocatable :: key(:, :)
        integer, allocatable :: count(:), slots(:)
        integer :: n = 0
    end type tally_t

contains

    !> `opaque(id)` marks nodes the printer replaces as a whole, such as a
    !> bound function. `constants` are number nodes that get a name of their own.
    function optimize_program(roots, opaque, constants) result(best)
        type(expr_t), intent(in) :: roots(:)
        logical, intent(in) :: opaque(:)
        integer, intent(in) :: constants(:)
        type(program_t) :: best
        type(graph_t) :: start, settled, g, best_graph
        integer :: k, split, cost, best_cost

        if (size(roots) == 0) return
        call build(start, roots, opaque, constants)
        if (.not. start%ok) return
        best_cost = huge(1)
        do split = SPLIT_WHOLE, SPLIT_ATOMS
            settled = start
            call settle(settled, split)
            if (.not. settled%ok) return
            do k = 0, size(ORDERS)
                g = settled
                if (k > 0) call rewrite(g, ORDERS(k))
                call absorb_coefficients(g)
                if (.not. g%ok) cycle
                cost = graph_cost(g)
                if (cost < best_cost) then
                    best_cost = cost
                    best_graph = g
                end if
            end do
        end do
        call lower(best_graph, roots, constants, best)
        best%cost = best_cost
    end function optimize_program

    !> Cost of the cheapest program found, or huge() without one.
    function program_cost(roots) result(cost)
        type(expr_t), intent(in) :: roots(:)
        integer :: cost
        type(program_t) :: program
        logical, allocatable :: opaque(:)

        cost = huge(cost)
        if (size(roots) == 0) return
        allocate (opaque(roots(1)%a%size()), source=.false.)
        program = optimize_program(roots, opaque, [integer ::])
        if (program%ok) cost = program%cost
    end function program_cost

    subroutine rewrite(g, order)
        type(graph_t), intent(inout) :: g
        character(*), intent(in) :: order
        integer, parameter :: MAX_ROUNDS = 40
        integer :: round, k
        logical :: changed, any_change

        do round = 1, MAX_ROUNDS
            any_change = .false.
            do k = 1, len(order)
                select case (order(k:k))
                case ("F"); call factor_sums(g, changed)
                case ("P"); call share_pairs(g, PRODUCT_OF, changed)
                case ("S"); call share_pairs(g, SUM_OF, changed)
                case default; changed = .false.
                end select
                if (.not. g%ok) return
                any_change = any_change .or. changed
            end do
            if (.not. any_change) return
        end do
    end subroutine rewrite

    ! ------------------------------------------------------- coefficients --

    pure function ratio(p, q) result(c)
        integer(int64), intent(in) :: p, q
        type(coef_t) :: c
        integer(int64) :: a, b, t

        a = abs(p); b = abs(q)
        do while (b /= 0_int64)
            t = mod(a, b); a = b; b = t
        end do
        if (a == 0_int64) a = 1_int64
        c%p = sign(1_int64, p)*sign(1_int64, q)*(abs(p)/a)
        c%q = abs(q)/a
    end function ratio

    !> Both factors are below LARGEST, so the products fit.
    pure function times(a, b) result(c)
        type(coef_t), intent(in) :: a, b
        type(coef_t) :: c

        c = ratio(a%p*b%p, a%q*b%q)
        c%x = a%x*b%x
        if (abs(c%p) >= LARGEST .or. c%q >= LARGEST) then
            c%x = c%x*(real(abs(c%p), dp)/real(c%q, dp))
            c%p = sign(1_int64, c%p)
            c%q = 1_int64
        end if
    end function times

    pure function inverse(a) result(c)
        type(coef_t), intent(in) :: a
        type(coef_t) :: c

        c = ratio(a%q*sign(1_int64, a%p), abs(a%p))
        if (a%x /= 1.0_dp) c%x = 1.0_dp/a%x
    end function inverse

    pure function plus(a, b) result(c)
        type(coef_t), intent(in) :: a, b
        type(coef_t) :: c
        real(dp) :: total

        if (same_real(a%x, b%x)) then
            c = ratio(a%p*b%q + b%p*a%q, a%q*b%q)
            c%x = a%x
            if (c%p == 0_int64) c%x = 1.0_dp
            c = times(c, coef_t())
        else
            total = value_of(a) + value_of(b)
            c = coef_t(p=merge(0_int64, nint(sign(1.0_dp, total), int64), .not. abs(total) > 0))
            if (abs(total) > 0) c%x = abs(total)
        end if
    end function plus

    pure real(dp) function value_of(c)
        type(coef_t), intent(in) :: c
        value_of = real(c%p, dp)/real(c%q, dp)*c%x
    end function value_of

    pure logical function same_real(a, b)
        real(dp), intent(in) :: a, b
        same_real = .not. (a < b .or. a > b)
    end function same_real

    pure logical function is_unit(c)
        type(coef_t), intent(in) :: c
        is_unit = abs(c%p) == 1_int64 .and. c%q == 1_int64 .and. same_real(c%x, 1.0_dp)
    end function is_unit

    pure logical function same_magnitude(a, b)
        type(coef_t), intent(in) :: a, b
        same_magnitude = abs(a%p) == abs(b%p) .and. a%q == b%q .and. same_real(a%x, b%x)
    end function same_magnitude

    pure function negative(c) result(m)
        type(coef_t), intent(in) :: c
        type(coef_t) :: m
        m = c
        m%p = -c%p
    end function negative

    pure function magnitude(c) result(m)
        type(coef_t), intent(in) :: c
        type(coef_t) :: m
        m = c
        m%p = abs(c%p)
    end function magnitude

    ! ------------------------------------------------------------- values --

    pure integer(int64) function mix(h, k)
        integer(int64), intent(in) :: h, k
        ! Multiplication modulo a prime below 2**31 keeps the product in range.
        mix = modulo((h + modulo(k, 2147483629_int64))*1000003_int64 + 12289_int64, &
            2147483629_int64)
    end function mix

    pure integer(int64) function hash_of(v) result(h)
        type(value_t), intent(in) :: v
        integer :: k

        h = mix(int(v%kind, int64), int(v%id, int64))
        if (.not. allocated(v%e)) return
        do k = 1, size(v%e)
            h = mix(h, int(v%e(k)%v, int64))
            h = mix(h, v%e(k)%c%p)
            h = mix(h, v%e(k)%c%q)
            h = mix(h, transfer(v%e(k)%c%x, 0_int64))
        end do
        if (.not. allocated(v%n)) return
        do k = 1, size(v%n)
            h = mix(h, int(v%n(k), int64))
        end do
    end function hash_of

    pure logical function same_value(a, b) result(same)
        type(value_t), intent(in) :: a, b
        integer :: k

        same = .false.
        if (a%kind /= b%kind .or. a%id /= b%id) return
        if (allocated(a%e) .neqv. allocated(b%e)) return
        if (allocated(a%e)) then
            if (size(a%e) /= size(b%e)) return
            do k = 1, size(a%e)
                if (a%e(k)%v /= b%e(k)%v) return
                if (a%e(k)%c%p /= b%e(k)%c%p .or. .not. &
                    same_magnitude(a%e(k)%c, b%e(k)%c)) return
            end do
        end if
        if (allocated(a%n)) then
            if (any(a%n /= b%n)) return
        end if
        same = .true.
    end function same_value

    !> Slot of `v` in the hash table: its index, or minus the free slot.
    integer function find_value(g, v) result(at)
        type(graph_t), intent(in) :: g
        type(value_t), intent(in) :: v
        integer :: slot

        slot = int(modulo(hash_of(v), int(size(g%slots), int64))) + 1
        do while (g%slots(slot) /= 0)
            if (same_value(g%v(g%slots(slot)), v)) then
                at = g%slots(slot)
                return
            end if
            slot = slot + 1
            if (slot > size(g%slots)) slot = 1
        end do
        at = -slot
    end function find_value

    integer function intern(g, v) result(at)
        type(graph_t), intent(inout) :: g
        type(value_t), intent(in) :: v
        type(value_t), allocatable :: grown(:)
        integer :: k

        at = find_value(g, v)
        if (at > 0) return
        if (g%n == size(g%v)) then
            allocate (grown(2*g%n))
            do k = 1, g%n
                call move_value(g%v(k), grown(k))
            end do
            call move_alloc(grown, g%v)
            deallocate (g%slots)
            allocate (g%slots(4*size(g%v)), source=0)
            call rehash(g)
            at = find_value(g, v)
        end if
        g%n = g%n + 1
        g%v(g%n) = v
        g%slots(-at) = g%n
        at = g%n
    end function intern

    subroutine move_value(from, to)
        type(value_t), intent(inout) :: from, to

        to%kind = from%kind
        to%id = from%id
        to%shareable = from%shareable
        to%grouped = from%grouped
        call move_alloc(from%e, to%e)
        call move_alloc(from%n, to%n)
    end subroutine move_value

    subroutine clear(g, capacity)
        type(graph_t), intent(inout) :: g
        integer, intent(in) :: capacity

        if (allocated(g%v)) deallocate (g%v)
        if (allocated(g%slots)) deallocate (g%slots)
        allocate (g%v(max(16, capacity)))
        allocate (g%slots(4*size(g%v)), source=0)
        g%n = 0
    end subroutine clear

    pure subroutine sort_edges(e, n)
        type(edge_t), intent(inout) :: e(:)
        integer, intent(inout), optional :: n(:)
        type(edge_t) :: held
        integer :: k, j, power

        do k = 2, size(e)
            held = e(k)
            if (present(n)) power = n(k)
            j = k - 1
            do while (j >= 1)
                if (e(j)%v <= held%v) exit
                e(j + 1) = e(j)
                if (present(n)) n(j + 1) = n(j)
                j = j - 1
            end do
            e(j + 1) = held
            if (present(n)) n(j + 1) = power
        end do
    end subroutine sort_edges

    !> c times the product of the values e(:)%v to the powers n.
    function product_edge(g, c, e, n) result(out)
        type(graph_t), intent(inout) :: g
        type(coef_t), intent(in) :: c
        type(edge_t), intent(in) :: e(:)
        integer, intent(in) :: n(:)
        type(edge_t) :: out
        type(value_t) :: v
        type(edge_t), allocatable :: f(:)
        integer, allocatable :: power(:)
        integer :: k, m

        out%c = c
        if (c%p == 0_int64) return
        f = e
        power = n
        call sort_edges(f, power)
        m = 0
        do k = 1, size(f)
            if (f(k)%v == ONE) cycle
            if (m > 0) then
                if (f(m)%v == f(k)%v) then
                    power(m) = power(m) + power(k)
                    if (power(m) == 0) m = m - 1
                    cycle
                end if
            end if
            m = m + 1
            f(m) = edge_t(coef_t(), f(k)%v)
            power(m) = power(k)
        end do
        if (m == 0) return
        if (m == 1 .and. power(1) == 1) then
            out%v = f(1)%v
            return
        end if
        v%kind = PRODUCT_OF
        v%e = f(1:m)
        v%n = power(1:m)
        out%v = intern(g, v)
    end function product_edge

    !> c times the sum of the terms e. Equal terms merge, and the sum is
    !> stored with the coefficient of most of its terms equal to one.
    function sum_edge(g, c, e) result(out)
        type(graph_t), intent(inout) :: g
        type(coef_t), intent(in) :: c
        type(edge_t), intent(in) :: e(:)
        type(edge_t) :: out
        type(value_t) :: v
        type(edge_t), allocatable :: f(:)
        type(coef_t) :: common
        integer :: k, j, m, units, votes, most, plus_signs

        out%c = c
        f = e
        call sort_edges(f)
        m = 0
        do k = 1, size(f)
            if (f(k)%c%p == 0_int64) cycle
            if (m > 0) then
                if (f(m)%v == f(k)%v) then
                    f(m)%c = plus(f(m)%c, f(k)%c)
                    if (f(m)%c%p == 0_int64) m = m - 1
                    cycle
                end if
            end if
            m = m + 1
            f(m) = f(k)
        end do
        if (m == 0) then
            out%c = coef_t(p=0_int64)
            return
        end if
        if (m == 1) then
            out%c = times(c, f(1)%c)
            out%v = f(1)%v
            return
        end if
        ! The common magnitude moves to the parent when that saves a product.
        units = 0
        most = 0
        do k = 1, m
            if (is_unit(f(k)%c)) units = units + 1
            votes = 0
            do j = 1, m
                if (same_magnitude(f(k)%c, f(j)%c)) votes = votes + 1
            end do
            if (votes > most) then
                most = votes
                common = magnitude(f(k)%c)
            end if
        end do
        if (most < 2 .or. most <= units + merge(0, 1, .not. is_unit(c))) common = coef_t()
        ! A sum and its negative are one value: most terms are positive, on a
        ! tie the first.
        plus_signs = count([(f(k)%c%p > 0_int64, k=1, m)])
        if (2*plus_signs < m .or. (2*plus_signs == m .and. f(1)%c%p < 0_int64)) &
            common = negative(common)
        if (.not. is_unit(common) .or. common%p < 0_int64) then
            do k = 1, m
                f(k)%c = times(f(k)%c, inverse(common))
                if (same_real(f(k)%c%x, 1.0_dp)) cycle
                if (same_magnitude(f(k)%c, common)) f(k)%c = coef_t()
            end do
            out%c = times(c, common)
        end if
        v%kind = SUM_OF
        v%e = f(1:m)
        out%v = intern(g, v)
    end function sum_edge

    function power_edge(g, base, n) result(out)
        type(graph_t), intent(inout) :: g
        type(edge_t), intent(in) :: base
        integer, intent(in) :: n
        type(edge_t) :: out
        type(coef_t) :: c, factor
        integer :: k

        factor = base%c
        if (n < 0) then
            if (base%c%p == 0_int64) then
                g%ok = .false.
                return
            end if
            factor = inverse(base%c)
        end if
        c = coef_t()
        do k = 1, abs(n)
            c = times(c, factor)
        end do
        if (.not. ieee_is_finite(c%x) .or. .not. c%x > 0.0_dp) g%ok = .false.
        out%c = c
        if (base%v == ONE) return
        if (g%v(base%v)%kind == PRODUCT_OF) then
            out = product_edge(g, c, g%v(base%v)%e, g%v(base%v)%n*n)
        else
            out = product_edge(g, c, [edge_t(coef_t(), base%v)], [n])
        end if
    end function power_edge

    ! -------------------------------------------------------- from the DAG --

    subroutine build(g, roots, opaque, constants)
        type(graph_t), intent(inout) :: g
        type(expr_t), intent(in) :: roots(:)
        logical, intent(in) :: opaque(:)
        integer, intent(in) :: constants(:)
        type(edge_t), allocatable :: memo(:)
        logical, allocatable :: done(:)
        integer :: k

        call clear(g, 1024)
        allocate (memo(size(opaque)), done(size(opaque)))
        done = .false.
        allocate (g%roots(size(roots)))
        do k = 1, size(roots)
            g%roots(k) = edge_of(roots(k)%id)
            if (.not. g%ok) return
        end do
    contains
        recursive function edge_of(id) result(out)
            integer, intent(in) :: id
            type(edge_t) :: out
            type(edge_t), allocatable :: parts(:), factors(:)
            integer, allocatable :: powers(:)
            type(coef_t) :: c
            integer :: k, exponent

            if (done(id)) then
                out = memo(id)
                return
            end if
            associate (a => roots(1)%a)
                out%v = ONE
                select case (a%kind_of(id))
                case (NK_INT, NK_RAT)
                    if (abs(a%num_of(id)) < LARGEST .and. a%den_of(id) < LARGEST .and. &
                        a%num_of(id) > -huge(0_int64)) then
                        out%c = ratio(a%num_of(id), a%den_of(id))
                    else
                        out = leaf_edge(id, .false.)
                    end if
                case (NK_REAL)
                    if (any(constants == id) .or. .not. ieee_is_finite(a%real_of(id)) .or. &
                        .not. abs(a%real_of(id)) > 0.0_dp) then
                        out = leaf_edge(id, .false.)
                    else
                        out%c = coef_t(p=nint(sign(1.0_dp, a%real_of(id)), int64), &
                            x=abs(a%real_of(id)))
                    end if
                case (NK_ADD)
                    allocate (parts(a%nargs_of(id)))
                    do k = 1, size(parts)
                        parts(k) = edge_of(a%arg_of(id, k))
                        if (.not. g%ok) return
                        if (parts(k)%v == ONE) cycle
                        if (g%v(parts(k)%v)%kind == SUM_OF) g%v(parts(k)%v)%grouped = .true.
                    end do
                    out = sum_edge(g, coef_t(), parts)
                case (NK_MUL)
                    c = coef_t()
                    allocate (factors(0), powers(0))
                    do k = 1, a%nargs_of(id)
                        out = edge_of(a%arg_of(id, k))
                        if (.not. g%ok) return
                        c = times(c, out%c)
                        if (out%v == ONE) cycle
                        if (g%v(out%v)%kind == PRODUCT_OF) then
                            factors = [factors, g%v(out%v)%e]
                            powers = [powers, g%v(out%v)%n]
                        else
                            factors = [factors, edge_t(coef_t(), out%v)]
                            powers = [powers, 1]
                        end if
                    end do
                    if (.not. ieee_is_finite(c%x) .or. .not. c%x > 0.0_dp) g%ok = .false.
                    out = product_edge(g, c, factors, powers)
                case (NK_POW)
                    exponent = a%arg_of(id, 2)
                    if (a%kind_of(exponent) == NK_INT .and. &
                        abs(a%num_of(exponent)) <= 1024_int64) then
                        out = edge_of(a%arg_of(id, 1))
                        if (g%ok) out = power_edge(g, out, int(a%num_of(exponent)))
                    else
                        out = call_edge(id)
                    end if
                case (NK_FUNC)
                    if (opaque(id)) then
                        out = leaf_edge(id, .true.)
                    else
                        out = call_edge(id)
                    end if
                case default
                    out = leaf_edge(id, .false.)
                end select
            end associate
            memo(id) = out
            done(id) = .true.
        end function edge_of

        recursive function call_edge(id) result(out)
            integer, intent(in) :: id
            type(edge_t) :: out
            type(value_t) :: v
            integer :: k, arg

            v%kind = CALL_OF
            associate (a => roots(1)%a)
                v%shareable = shareable_head(a, id)
                allocate (v%e(a%nargs_of(id)))
                do k = 1, size(v%e)
                    arg = a%arg_of(id, k)
                    ! A number keeps its node: an integer order stays integer.
                    if (a%kind_of(arg) == NK_INT .or. a%kind_of(arg) == NK_RAT .or. &
                        a%kind_of(arg) == NK_REAL) then
                        v%e(k) = leaf_edge(arg, .false.)
                    else
                        v%e(k) = edge_of(arg)
                    end if
                    if (.not. g%ok) return
                end do
            end associate
            ! The head is that of any node with the same arguments.
            v%id = head_of(id)
            out%v = intern(g, v)
        end function call_edge

        !> The first node seen with the head of node id.
        integer function head_of(id) result(first)
            integer, intent(in) :: id
            integer :: k

            associate (a => roots(1)%a)
                do k = 1, g%n
                    if (g%v(k)%kind /= CALL_OF) cycle
                    first = g%v(k)%id
                    if (a%kind_of(first) /= a%kind_of(id)) cycle
                    if (a%kind_of(id) == NK_POW) return
                    if (chars(a%name_of(first)) == chars(a%name_of(id))) return
                end do
            end associate
            first = id
        end function head_of

        function leaf_edge(id, call) result(out)
            integer, intent(in) :: id
            logical, intent(in) :: call
            type(edge_t) :: out
            type(value_t) :: v

            v%id = id
            v%shareable = call .or. any(constants == id)
            out%v = intern(g, v)
        end function leaf_edge
    end subroutine build

    !> Conditions are logical and the branches of a piecewise function have no
    !> value of their own, so neither fits a real temporary.
    logical function shareable_head(a, id) result(yes)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id

        yes = .true.
        if (a%kind_of(id) /= NK_FUNC) return
        select case (chars(a%name_of(id)))
        case ("Less", "LessEqual", "Greater", "GreaterEqual", "Equal", "Unequal", &
                "And", "Or", "Not", "List", "True", "False")
            yes = .false.
        end select
    end function shareable_head

    ! ---------------------------------------------------------- rebuilding --

    !> The number of values that read each value, a root counting as one.
    subroutine count_uses(g, uses)
        type(graph_t), intent(in) :: g
        integer, allocatable, intent(out) :: uses(:)
        integer :: k

        allocate (uses(0:g%n), source=0)
        do k = 1, size(g%roots)
            call visit(g%roots(k)%v)
        end do
    contains
        recursive subroutine visit(v)
            integer, intent(in) :: v
            integer :: j

            uses(v) = uses(v) + 1
            if (uses(v) > 1 .or. v == ONE) return
            if (.not. allocated(g%v(v)%e)) return
            do j = 1, size(g%v(v)%e)
                call visit(g%v(v)%e(j)%v)
            end do
        end subroutine visit
    end subroutine count_uses

    !> Rebuild the reachable values from the leaves up, with value v replaced
    !> by alias(v) where that is set. A product used once is merged into the
    !> product that reads it, and a sum into a sum, so that later passes see
    !> all their operands.
    subroutine rebuild(g, alias, has_alias)
        type(graph_t), intent(inout) :: g
        type(edge_t), intent(in), optional :: alias(:)
        logical, intent(in), optional :: has_alias(:)
        type(graph_t) :: new
        type(edge_t), allocatable :: memo(:)
        logical, allocatable :: done(:)
        integer, allocatable :: uses(:)
        integer :: k

        call count_uses(g, uses)
        call clear(new, g%n)
        allocate (memo(0:g%n), done(0:g%n))
        done = .false.
        allocate (new%roots(size(g%roots)))
        do k = 1, size(g%roots)
            new%roots(k) = mapped_edge(g%roots(k))
        end do
        new%ok = new%ok .and. g%ok
        call move_alloc(new%v, g%v)
        call move_alloc(new%slots, g%slots)
        call move_alloc(new%roots, g%roots)
        g%n = new%n
        g%ok = new%ok
    contains
        recursive function mapped_edge(e) result(out)
            type(edge_t), intent(in) :: e
            type(edge_t) :: out

            out = mapped(e%v)
            out%c = times(e%c, out%c)
        end function mapped_edge

        recursive function mapped(v) result(out)
            integer, intent(in) :: v
            type(edge_t) :: out
            type(edge_t), allocatable :: e(:), f(:)
            integer, allocatable :: n(:)
            type(value_t) :: made
            type(edge_t) :: part, power
            type(coef_t) :: c
            integer :: k, j
            logical :: merges

            if (done(v)) then
                out = memo(v)
                return
            end if
            out%v = ONE
            if (v == ONE) return
            if (present(has_alias)) then
                if (v <= size(has_alias)) then
                    if (has_alias(v)) then
                        out = mapped_edge(alias(v))
                        memo(v) = out
                        done(v) = .true.
                        return
                    end if
                end if
            end if
            select case (g%v(v)%kind)
            case (PRODUCT_OF)
                c = coef_t()
                allocate (f(0), n(0))
                do k = 1, size(g%v(v)%e)
                    part = mapped(g%v(v)%e(k)%v)
                    power = power_coefficient(part%c, g%v(v)%n(k))
                    c = times(c, power%c)
                    if (part%v == ONE) cycle
                    merges = new%v(part%v)%kind == PRODUCT_OF .and. uses(g%v(v)%e(k)%v) == 1
                    if (merges) then
                        f = [f, new%v(part%v)%e]
                        n = [n, new%v(part%v)%n*g%v(v)%n(k)]
                    else
                        f = [f, edge_t(coef_t(), part%v)]
                        n = [n, g%v(v)%n(k)]
                    end if
                end do
                out = product_edge(new, c, f, n)
            case (SUM_OF)
                allocate (e(0))
                do k = 1, size(g%v(v)%e)
                    part = mapped_edge(g%v(v)%e(k))
                    merges = .false.
                    if (part%v /= ONE) merges = new%v(part%v)%kind == SUM_OF .and. &
                        uses(g%v(v)%e(k)%v) == 1 .and. is_unit(part%c) .and. &
                        .not. new%v(part%v)%grouped
                    if (merges) then
                        f = new%v(part%v)%e
                        do j = 1, size(f)
                            f(j)%c = times(f(j)%c, part%c)
                        end do
                        e = [e, f]
                    else
                        e = [e, part]
                    end if
                end do
                out = sum_edge(new, coef_t(), e)
                if (g%v(v)%grouped .and. out%v /= ONE) then
                    if (new%v(out%v)%kind == SUM_OF) new%v(out%v)%grouped = .true.
                end if
            case (RECIPROCAL)
                part = mapped(g%v(v)%e(1)%v)
                out = reciprocal_edge(new, part)
            case (LEAF)
                out%v = intern(new, g%v(v))
            case default
                made%kind = g%v(v)%kind
                made%id = g%v(v)%id
                made%shareable = g%v(v)%shareable
                allocate (made%e(size(g%v(v)%e)))
                do k = 1, size(made%e)
                    made%e(k) = mapped_edge(g%v(v)%e(k))
                end do
                out%v = intern(new, made)
            end select
            memo(v) = out
            done(v) = .true.
        end function mapped
    end subroutine rebuild

    pure function power_coefficient(c, n) result(out)
        type(coef_t), intent(in) :: c
        integer, intent(in) :: n
        type(edge_t) :: out
        integer :: k

        do k = 1, abs(n)
            out%c = times(out%c, c)
        end do
        if (n < 0) out%c = inverse(out%c)
    end function power_coefficient

    function reciprocal_edge(g, base) result(out)
        type(graph_t), intent(inout) :: g
        type(edge_t), intent(in) :: base
        type(edge_t) :: out
        type(value_t) :: v

        if (base%c%p == 0_int64) then
            g%ok = .false.
            return
        end if
        out%c = inverse(base%c)
        if (base%v == ONE) return
        v%kind = RECIPROCAL
        v%e = [edge_t(coef_t(), base%v)]
        out%v = intern(g, v)
    end function reciprocal_edge

    !> Replace the negative powers of every product by reciprocal values. The
    !> denominators are taken by increasing number of factors, and one that is
    !> a product of reciprocals already present needs no division of its own.
    subroutine settle(g, split)
        type(graph_t), intent(inout) :: g
        integer, intent(in) :: split
        integer, allocatable :: uses(:), order(:), weight(:)
        type(edge_t), allocatable :: alias(:), f(:)
        logical, allocatable :: has_alias(:)
        integer, allocatable :: n(:), have(:), above(:), left(:), root(:)
        integer :: k, j, i, m, held, times_in, found, count_old
        type(edge_t) :: base
        type(value_t) :: probe

        call count_uses(g, uses)
        allocate (order(0), weight(0))
        do k = 1, g%n
            if (uses(k) == 0 .or. g%v(k)%kind /= PRODUCT_OF) cycle
            if (all(g%v(k)%n > 0)) cycle
            order = [order, k]
            weight = [weight, -sum(primitive(pack(g%v(k)%n, g%v(k)%n < 0)))]
        end do
        do k = 2, size(order)
            held = order(k); m = weight(k)
            j = k - 1
            do while (j >= 1)
                if (weight(j) <= m) exit
                order(j + 1) = order(j); weight(j + 1) = weight(j)
                j = j - 1
            end do
            order(j + 1) = held; weight(j + 1) = m
        end do
        count_old = g%n
        allocate (alias(count_old), has_alias(count_old))
        has_alias = .false.
        allocate (have(0))
        do k = 1, size(order)
            f = pack(g%v(order(k))%e, g%v(order(k))%n > 0)
            n = pack(g%v(order(k))%n, g%v(order(k))%n > 0)
            above = pack([(j, j=1, size(g%v(order(k))%e))], g%v(order(k))%n < 0)
            left = -g%v(order(k))%n(above)
            root = g%v(order(k))%e(above)%v
            ! Reciprocals of several factors first.
            do i = size(have), 1, -1
                times_in = contained(g, have(i), root, left)
                if (times_in == 0) cycle
                call remove(g, have(i), root, left, times_in)
                f = [f, edge_t(coef_t(), have(i))]
                n = [n, times_in]
            end do
            if (split == SPLIT_ATOMS) then
                do j = 1, size(left)
                    if (left(j) == 0) cycle
                    probe%kind = RECIPROCAL
                    probe%e = [edge_t(coef_t(), root(j))]
                    found = intern(g, probe)
                    have = [have, found]
                    f = [f, edge_t(coef_t(), found)]
                    n = [n, left(j)]
                    left(j) = 0
                end do
            else if (split == SPLIT_WHOLE .and. any(left > 0) .and. &
                any(left < -g%v(order(k))%n(above))) then
                ! Covering a part saves no division, so keep one quotient.
                f = pack(g%v(order(k))%e, g%v(order(k))%n > 0)
                n = pack(g%v(order(k))%n, g%v(order(k))%n > 0)
                left = -g%v(order(k))%n(above)
            end if
            if (any(left > 0)) then
                m = maxval(left)/maxval(primitive(left))
                base = product_edge(g, coef_t(), pack([(edge_t(coef_t(), root(j)), &
                    j=1, size(root))], left > 0), pack(primitive(left), left > 0))
                probe%kind = RECIPROCAL
                probe%e = [base]
                found = intern(g, probe)
                have = [have, found]
                f = [f, edge_t(coef_t(), found)]
                n = [n, m]
            end if
            alias(order(k)) = product_edge(g, coef_t(), f, n)
            has_alias(order(k)) = .true.
        end do
        call rebuild(g, alias, has_alias)
        call rebuild(g)
    end subroutine settle

    !> n divided by the greatest common divisor of its entries, sign kept.
    pure function primitive(n) result(out)
        integer, intent(in) :: n(:)
        integer, allocatable :: out(:)
        integer :: k, a, b, t

        a = 0
        do k = 1, size(n)
            b = abs(n(k))
            do while (b /= 0)
                t = mod(a, b); a = b; b = t
            end do
        end do
        out = n/max(1, a)
    end function primitive

    !> How often the base of the reciprocal r divides the denominator.
    pure integer function contained(g, r, root, left) result(times_in)
        type(graph_t), intent(in) :: g
        integer, intent(in) :: r, root(:), left(:)
        integer :: b, j, at

        b = g%v(r)%e(1)%v
        times_in = 0
        if (g%v(b)%kind /= PRODUCT_OF) then
            at = findloc(root, b, 1)
            if (at > 0) times_in = left(at)
            return
        end if
        times_in = huge(1)
        do j = 1, size(g%v(b)%e)
            at = findloc(root, g%v(b)%e(j)%v, 1)
            if (at == 0) then
                times_in = 0
                return
            end if
            times_in = min(times_in, left(at)/g%v(b)%n(j))
        end do
    end function contained

    pure subroutine remove(g, r, root, left, times_in)
        type(graph_t), intent(in) :: g
        integer, intent(in) :: r, root(:), times_in
        integer, intent(inout) :: left(:)
        integer :: b, j, at

        b = g%v(r)%e(1)%v
        if (g%v(b)%kind /= PRODUCT_OF) then
            at = findloc(root, b, 1)
            left(at) = left(at) - times_in
            return
        end if
        do j = 1, size(g%v(b)%e)
            at = findloc(root, g%v(b)%e(j)%v, 1)
            left(at) = left(at) - times_in*g%v(b)%n(j)
        end do
    end subroutine remove

    ! ------------------------------------------------------------ rewrites --

    !> In every sum take the best common factor out of the terms that hold it.
    subroutine factor_sums(g, changed)
        type(graph_t), intent(inout) :: g
        logical, intent(out) :: changed
        integer, allocatable :: uses(:)
        type(edge_t), allocatable :: alias(:)
        logical, allocatable :: has_alias(:)
        integer :: k, n_old
        logical :: found
        integer, parameter :: MAX_PASSES = 200
        integer :: pass

        changed = .false.
        do pass = 1, MAX_PASSES
            call count_uses(g, uses)
            n_old = g%n
            if (allocated(alias)) deallocate (alias, has_alias)
            allocate (alias(n_old), has_alias(n_old))
            has_alias = .false.
            do k = 1, n_old
                if (uses(k) == 0 .or. g%v(k)%kind /= SUM_OF) cycle
                call factor_one(g, uses, k, alias(k), found)
                has_alias(k) = found
            end do
            if (.not. any(has_alias)) return
            changed = .true.
            call rebuild(g, alias, has_alias)
            if (.not. g%ok) return
        end do
    end subroutine factor_sums

    subroutine factor_one(g, uses, s, out, found)
        type(graph_t), intent(inout) :: g
        integer, intent(in) :: uses(0:), s
        type(edge_t), intent(out) :: out
        logical, intent(out) :: found
        type(edge_t), allocatable :: terms(:), inner(:), rest(:)
        type(edge_t) :: cofactor, whole
        type(tally_t) :: tally
        integer :: k, j, f, gain, best_gain, best, v

        found = .false.
        terms = g%v(s)%e
        call tally_reset(tally, 4*size(terms))
        do k = 1, size(terms)
            v = terms(k)%v
            if (v == ONE) cycle
            call tally_add(tally, int(v, int64), 0_int64, 0_int64)
            if (g%v(v)%kind /= PRODUCT_OF) cycle
            do j = 1, size(g%v(v)%e)
                call tally_add(tally, int(g%v(v)%e(j)%v, int64), 0_int64, 0_int64)
            end do
        end do
        best_gain = 0
        best = 0
        do k = 1, tally%n
            if (tally%count(k) < 2) cycle
            f = int(tally%key(1, k))
            gain = factor_gain(f)
            if (gain > best_gain) then
                best_gain = gain
                best = f
            end if
        end do
        if (best == 0) return
        call divide_terms(best, inner, rest)
        cofactor = sum_edge(g, coef_t(), inner)
        whole = product_edge(g, cofactor%c, &
            [edge_t(coef_t(), best), edge_t(coef_t(), cofactor%v)], [1, 1])
        out = sum_edge(g, coef_t(), [rest, whole])
        found = .true.
    contains
        !> inner: the terms that hold f, divided by it.
        subroutine divide_terms(f, inner, rest)
            integer, intent(in) :: f
            type(edge_t), allocatable, intent(out) :: inner(:), rest(:)
            integer :: k, at, v
            integer, allocatable :: n(:)
            type(edge_t) :: part

            allocate (inner(0), rest(0))
            do k = 1, size(terms)
                v = terms(k)%v
                at = 0
                if (v /= ONE) then
                    if (v == f) then
                        inner = [inner, edge_t(terms(k)%c, ONE)]
                        cycle
                    end if
                    if (g%v(v)%kind == PRODUCT_OF) at = findloc(g%v(v)%e%v, f, 1)
                end if
                if (at == 0) then
                    rest = [rest, terms(k)]
                    cycle
                end if
                n = g%v(v)%n
                n(at) = n(at) - 1
                part = product_edge(g, terms(k)%c, pack(g%v(v)%e, n > 0), pack(n, n > 0))
                inner = [inner, part]
            end do
        end subroutine divide_terms

        !> Operations saved by taking f out of the sum.
        integer function factor_gain(f) result(gain)
            integer, intent(in) :: f
            type(edge_t), allocatable :: e(:)
            type(value_t) :: probe
            integer :: k, at, v, taken, scaled_before, scaled_after, factors
            integer, allocatable :: n(:)
            type(coef_t) :: common
            logical :: known

            gain = 0
            taken = 0
            scaled_before = 0
            known = .true.
            allocate (e(size(terms)))
            do k = 1, size(terms)
                v = terms(k)%v
                if (v == ONE) cycle
                if (v == f) then
                    taken = taken + 1
                    e(taken) = edge_t(terms(k)%c, ONE)
                    if (.not. is_unit(terms(k)%c)) scaled_before = scaled_before + 1
                    cycle
                end if
                if (g%v(v)%kind /= PRODUCT_OF) cycle
                at = findloc(g%v(v)%e%v, f, 1)
                if (at == 0) cycle
                taken = taken + 1
                if (.not. is_unit(terms(k)%c)) scaled_before = scaled_before + 1
                n = g%v(v)%n
                n(at) = n(at) - 1
                factors = count(n > 0)
                if (factors == 1 .and. maxval(n) == 1) then
                    e(taken) = edge_t(terms(k)%c, g%v(v)%e(maxloc(n, 1))%v)
                    if (uses(v) == 1) gain = gain + 1
                else
                    probe%kind = PRODUCT_OF
                    probe%e = pack(g%v(v)%e, n > 0)
                    probe%n = pack(n, n > 0)
                    at = find_value(g, probe)
                    if (at > 0 .and. at <= ubound(uses, 1)) then
                        ! The cofactor is computed already.
                        e(taken) = edge_t(terms(k)%c, at)
                        if (uses(v) == 1) gain = gain + product_cost(g%v(v))
                    else
                        known = .false.
                        if (uses(v) == 1) then
                            gain = gain + product_cost(g%v(v)) - product_cost(probe)
                        else
                            gain = gain - product_cost(probe)
                        end if
                    end if
                end if
            end do
            if (taken < 2) then
                gain = 0
                return
            end if
            gain = gain - 1
            common = magnitude(e(1)%c)
            scaled_after = 0
            if (all([(same_magnitude(e(k)%c, common), k=1, taken)])) then
                if (.not. is_unit(common)) scaled_after = 1
            else
                scaled_after = scaled_before
            end if
            gain = gain + scaled_before - scaled_after
            if (known) then
                if (sum_exists(e(1:taken))) gain = gain + taken - 1
            end if
        end function factor_gain

        logical function sum_exists(e)
            type(edge_t), intent(in) :: e(:)
            type(edge_t) :: made
            integer :: before

            before = g%n
            made = sum_edge(g, coef_t(), e)
            sum_exists = made%v <= ubound(uses, 1)
            if (sum_exists .and. made%v /= ONE) sum_exists = uses(made%v) > 0
            if (g%n > before) call forget_last(g)
        end function sum_exists
    end subroutine factor_one

    !> Take the value interned last out again.
    subroutine forget_last(g)
        type(graph_t), intent(inout) :: g
        integer :: slot

        ! Nothing was interned after it, so no probe sequence passes over its slot.
        slot = findloc(g%slots, g%n, 1)
        g%slots(slot) = 0
        g%n = g%n - 1
    end subroutine forget_last

    !> Compute once the pairs of factors, or of terms, that most values share.
    subroutine share_pairs(g, kind, changed)
        type(graph_t), intent(inout) :: g
        integer, intent(in) :: kind
        logical, intent(out) :: changed
        type(tally_t) :: tally
        integer, allocatable :: uses(:), order(:), first(:), next(:), member(:)
        logical, allocatable :: touched(:)
        type(edge_t) :: pair(2), whole
        integer :: k, j, i, n_old, links, pass, most, u, applied, v
        integer, parameter :: MAX_PASSES = 2000

        changed = .false.
        do pass = 1, MAX_PASSES
            call count_uses(g, uses)
            n_old = g%n
            call tally_reset(tally, 8*n_old)
            do k = 1, n_old
                if (uses(k) == 0 .or. g%v(k)%kind /= kind) cycle
                do i = 1, size(g%v(k)%e)
                    if (kind == PRODUCT_OF) then
                        if (g%v(k)%n(i) > 1) call add_pair(k, i, i)
                    end if
                    do j = i + 1, size(g%v(k)%e)
                        call add_pair(k, i, j)
                    end do
                end do
            end do
            if (tally%n == 0) return
            most = maxval(tally%count(:tally%n))
            if (most < 2) return
            ! Lists of the values that hold each operand.
            if (allocated(first)) deallocate (first, next, member, touched)
            links = 0
            do k = 1, n_old
                if (uses(k) > 0 .and. g%v(k)%kind == kind) links = links + size(g%v(k)%e)
            end do
            allocate (first(0:n_old), source=0)
            allocate (next(links), member(links), touched(n_old))
            touched = .false.
            links = 0
            do k = n_old, 1, -1
                if (uses(k) == 0 .or. g%v(k)%kind /= kind) cycle
                do j = 1, size(g%v(k)%e)
                    links = links + 1
                    u = g%v(k)%e(j)%v
                    member(links) = k
                    next(links) = first(u)
                    first(u) = links
                end do
            end do
            applied = 0
            order = by_count(tally)
            do k = 1, size(order)
                call apply_pair(tally%key(:, order(k)), tally%count(order(k)))
                if (.not. g%ok) return
            end do
            if (applied == 0) return
            changed = .true.
            call rehash(g)
            call rebuild(g)
            if (.not. g%ok) return
        end do
    contains
        subroutine add_pair(v, i, j)
            integer, intent(in) :: v, i, j
            integer(int64) :: key(3)

            key = pair_key(g%v(v), kind, i, j)
            if (key(1) /= 0_int64) call add_key(tally, key)
        end subroutine add_pair

        subroutine apply_pair(key, expected)
            integer(int64), intent(in) :: key(3)
            integer, intent(in) :: expected
            integer :: at, v, i, j, a, b, m, n_found
            integer, allocatable :: holders(:)
            type(coef_t) :: lead

            a = int(key(1)/LARGEST)
            b = int(modulo(key(1), LARGEST))
            allocate (holders(0))
            at = first(a)
            do while (at > 0)
                v = member(at)
                at = next(at)
                if (touched(v)) cycle
                i = findloc(g%v(v)%e%v, a, 1)
                j = findloc(g%v(v)%e%v, b, 1)
                if (i == 0 .or. j == 0) cycle
                if (any(pair_key(g%v(v), kind, i, j) /= key)) cycle
                if (kind == PRODUCT_OF .and. a == b) then
                    if (g%v(v)%n(i) < 2) cycle
                end if
                holders = [holders, v]
            end do
            n_found = size(holders)
            if (n_found < 2) return
            ! A value touched before may hold the pair no longer; the next
            ! pass counts again.
            if (n_found < expected) return
            v = holders(1)
            i = findloc(g%v(v)%e%v, a, 1)
            j = findloc(g%v(v)%e%v, b, 1)
            if (kind == PRODUCT_OF) then
                if (a == b) then
                    whole = product_edge(g, coef_t(), [edge_t(coef_t(), a)], [2])
                else
                    pair(1) = edge_t(coef_t(), a)
                    pair(2) = edge_t(coef_t(), b)
                    whole = product_edge(g, coef_t(), pair, [1, 1])
                end if
            else
                whole = sum_edge(g, coef_t(), [g%v(v)%e(i), g%v(v)%e(j)])
            end if
            do m = 1, n_found
                v = holders(m)
                if (v == whole%v) cycle
                i = findloc(g%v(v)%e%v, a, 1)
                j = findloc(g%v(v)%e%v, b, 1)
                if (kind == PRODUCT_OF) then
                    call replace_factors(g%v(v), i, j, whole%v)
                else
                    lead = times(g%v(v)%e(i)%c, inverse(term_coefficient(g%v(whole%v), a)))
                    call replace_terms(g%v(v), i, j, edge_t(lead, whole%v))
                end if
                touched(v) = .true.
            end do
            applied = applied + 1
        end subroutine apply_pair
    end subroutine share_pairs

    !> The keys counted at least twice, the most frequent first and equal ones
    !> in order of appearance.
    pure function by_count(t) result(order)
        type(tally_t), intent(in) :: t
        integer, allocatable :: order(:), start(:)
        integer :: k, c

        allocate (start(2:maxval(t%count(:t%n)) + 1), source=0)
        do k = 1, t%n
            if (t%count(k) > 1) start(t%count(k)) = start(t%count(k)) + 1
        end do
        do c = ubound(start, 1) - 1, 2, -1
            start(c) = start(c) + start(c + 1)
        end do
        allocate (order(start(2)))
        do k = t%n, 1, -1
            c = t%count(k)
            if (c < 2) cycle
            order(start(c)) = k
            start(c) = start(c) - 1
        end do
    end function by_count

    pure function term_coefficient(v, term) result(c)
        type(value_t), intent(in) :: v
        integer, intent(in) :: term
        type(coef_t) :: c
        c = v%e(findloc(v%e%v, term, 1))%c
    end function term_coefficient

    !> Operands i and j of v; for terms also the ratio of their coefficients.
    !> Zero when the ratio is not exact.
    pure function pair_key(v, kind, i, j) result(key)
        type(value_t), intent(in) :: v
        integer, intent(in) :: kind, i, j
        integer(int64) :: key(3)
        type(coef_t) :: c

        key = 0_int64
        key(1) = int(v%e(min(i, j))%v, int64)*LARGEST + int(v%e(max(i, j))%v, int64)
        if (kind == PRODUCT_OF) return
        if (.not. same_real(v%e(i)%c%x, v%e(j)%c%x)) then
            key(1) = 0_int64
            return
        end if
        c = times(coef_t(v%e(max(i, j))%c%p, v%e(max(i, j))%c%q), &
            inverse(coef_t(v%e(min(i, j))%c%p, v%e(min(i, j))%c%q)))
        key(2) = c%p
        key(3) = c%q
        if (.not. same_real(c%x, 1.0_dp)) key(1) = 0_int64
    end function pair_key

    pure subroutine replace_factors(v, i, j, whole)
        type(value_t), intent(inout) :: v
        integer, intent(in) :: i, j, whole
        integer :: power
        type(edge_t), allocatable :: e(:)
        integer, allocatable :: n(:)

        n = v%n
        if (i == j) then
            power = n(i)/2
            n(i) = n(i) - 2*power
        else
            power = min(n(i), n(j))
            n(i) = n(i) - power
            n(j) = n(j) - power
        end if
        e = [pack(v%e, n > 0), edge_t(coef_t(), whole)]
        n = [pack(n, n > 0), power]
        call sort_edges(e, n)
        v%e = e
        v%n = n
    end subroutine replace_factors

    pure subroutine replace_terms(v, i, j, whole)
        type(value_t), intent(inout) :: v
        integer, intent(in) :: i, j
        type(edge_t), intent(in) :: whole
        type(edge_t), allocatable :: e(:)
        integer :: k

        e = [pack(v%e, [(k /= i .and. k /= j, k=1, size(v%e))]), whole]
        call sort_edges(e)
        v%e = e
    end subroutine replace_terms

    !> Enter all values again. Changes in place can make two of them equal,
    !> and the first then stands for both until the next rebuild.
    subroutine rehash(g)
        type(graph_t), intent(inout) :: g
        integer :: k, at

        g%slots = 0
        do k = 1, g%n
            at = find_value(g, g%v(k))
            if (at < 0) g%slots(-at) = k
        end do
    end subroutine rehash

    ! --------------------------------------------------------------- tally --

    subroutine tally_reset(t, capacity)
        type(tally_t), intent(inout) :: t
        integer, intent(in) :: capacity

        t%n = 0
        if (allocated(t%key)) deallocate (t%key, t%count, t%slots)
        allocate (t%key(3, max(16, capacity)), t%count(max(16, capacity)))
        allocate (t%slots(4*max(16, capacity)), source=0)
    end subroutine tally_reset

    subroutine add_key(t, key)
        type(tally_t), intent(inout) :: t
        integer(int64), intent(in) :: key(3)
        call tally_add(t, key(1), key(2), key(3))
    end subroutine add_key

    subroutine tally_add(t, a, b, c)
        type(tally_t), intent(inout) :: t
        integer(int64), intent(in) :: a, b, c
        integer(int64), allocatable :: key(:, :)
        integer, allocatable :: counts(:)
        integer :: slot, k

        slot = slot_of(a, b, c)
        if (t%slots(slot) > 0) then
            t%count(t%slots(slot)) = t%count(t%slots(slot)) + 1
            return
        end if
        if (t%n == size(t%count)) then
            allocate (key(3, 2*t%n), counts(2*t%n))
            key(:, :t%n) = t%key
            counts(:t%n) = t%count
            call move_alloc(key, t%key)
            call move_alloc(counts, t%count)
            deallocate (t%slots)
            allocate (t%slots(4*size(t%count)), source=0)
            do k = 1, t%n
                t%slots(slot_of(t%key(1, k), t%key(2, k), t%key(3, k))) = k
            end do
            slot = slot_of(a, b, c)
        end if
        t%n = t%n + 1
        t%key(:, t%n) = [a, b, c]
        t%count(t%n) = 1
        t%slots(slot) = t%n
    contains
        integer function slot_of(a, b, c) result(slot)
            integer(int64), intent(in) :: a, b, c
            slot = int(modulo(mix(mix(mix(17_int64, a), b), c), &
                int(size(t%slots), int64))) + 1
            do while (t%slots(slot) /= 0)
                if (all(t%key(:, t%slots(slot)) == [a, b, c])) return
                slot = slot + 1
                if (slot > size(t%slots)) slot = 1
            end do
        end function slot_of
    end subroutine tally_add

    ! ---------------------------------------------------------------- cost --

    pure integer function power_cost(n)
        integer, intent(in) :: n
        power_cost = bit_size(n) - leadz(n) - 1 + popcnt(n) - 1
    end function power_cost

    pure integer function product_cost(v)
        type(value_t), intent(in) :: v
        integer :: k
        product_cost = size(v%e) - 1 + sum([(power_cost(v%n(k)), k=1, size(v%n))])
    end function product_cost

    integer function graph_cost(g) result(cost)
        type(graph_t), intent(in) :: g
        integer, allocatable :: uses(:)
        type(tally_t) :: scaled
        integer :: k, j, quotients

        call count_uses(g, uses)
        call tally_reset(scaled, 64)
        cost = 0
        do k = 1, g%n
            if (uses(k) == 0) cycle
            select case (g%v(k)%kind)
            case (LEAF)
                if (g%v(k)%shareable) cost = cost + 1
                cycle
            case (SUM_OF)
                cost = cost + size(g%v(k)%e) - 1
            case (PRODUCT_OF)
                ! x*(1/a) prints as the division x/a alone.
                quotients = count([(g%v(g%v(k)%e(j)%v)%kind == RECIPROCAL .and. &
                    uses(g%v(k)%e(j)%v) == 1, j=1, size(g%v(k)%e))])
                cost = cost + product_cost(g%v(k)) - min(quotients, size(g%v(k)%e) - 1)
            case (RECIPROCAL)
                cost = cost + DIVISION_COST
            case (CALL_OF)
                if (g%v(k)%shareable) cost = cost + CALL_COST
            end select
            do j = 1, size(g%v(k)%e)
                call scale(g%v(k)%e(j))
            end do
        end do
        do k = 1, size(g%roots)
            call scale(g%roots(k))
        end do
        cost = cost + scaled%n
    contains
        !> Each multiple c*v is computed once.
        subroutine scale(e)
            type(edge_t), intent(in) :: e
            if (is_unit(e%c) .or. e%v == ONE) return
            call add_key(scaled, scaled_key(e%c, e%v))
        end subroutine scale
    end function graph_cost

    ! ---------------------------------------------------------- to the DAG --

    !> Give a symbol to every value with more than one reader and write the
    !> others into the expression that reads them.
    subroutine lower(g, roots, constants, out)
        type(graph_t), intent(inout) :: g
        type(expr_t), intent(in) :: roots(:)
        integer, intent(in) :: constants(:)
        type(program_t), intent(out) :: out
        integer, allocatable :: uses(:), node(:)
        integer :: k, n

        call share_multiples(g)
        call count_uses(g, uses)
        allocate (node(g%n), source=0)
        allocate (out%symbols(g%n), out%definitions(g%n), out%root_end(size(roots)))
        n = 0
        out%roots = roots
        do k = 1, size(roots)
            out%roots(k)%id = edge_node(g%roots(k))
            out%root_end(k) = n
        end do
        out%symbols = out%symbols(:n)
        out%definitions = out%definitions(:n)
        out%ok = g%ok
    contains
        recursive integer function edge_node(e) result(id)
            type(edge_t), intent(in) :: e
            integer :: args(2)

            associate (a => roots(1)%a)
                if (e%v == ONE) then
                    id = number(e%c)
                    return
                end if
                if (e%c%p < 0_int64 .and. g%v(e%v)%kind == SUM_OF .and. uses(e%v) == 1 .and. &
                    is_unit(e%c)) then
                    ! -(a - b) reads b - a.
                    id = negative_sum(e%v)
                    return
                end if
                id = value_node(e%v)
                if (is_unit(e%c) .and. e%c%p > 0_int64) return
                args = [number(e%c), id]
                id = a%mul(args)
            end associate
        end function edge_node

        !> Term of a sum. An addition inside an addition would lose its
        !> brackets, so a grouped sum is always subtracted: s - (b - a).
        recursive integer function term_node(e) result(id)
            type(edge_t), intent(in) :: e

            id = 0
            if (e%v /= ONE) then
                if (g%v(e%v)%grouped .and. uses(e%v) == 1 .and. is_unit(e%c)) then
                    if (e%c%p > 0_int64) then
                        id = negative_sum(e%v)
                    else
                        id = value_node(e%v)
                    end if
                    id = roots(1)%a%mul([roots(1)%a%int(-1_int64), id])
                end if
            end if
            if (id == 0) id = edge_node(e)
        end function term_node

        recursive integer function negative_sum(v) result(id)
            integer, intent(in) :: v
            type(edge_t) :: term
            integer :: args(size(g%v(v)%e)), k

            do k = 1, size(args)
                term = g%v(v)%e(k)
                term%c = negative(term%c)
                args(k) = term_node(term)
            end do
            id = roots(1)%a%add(args)
        end function negative_sum

        integer function number(c) result(id)
            type(coef_t), intent(in) :: c

            associate (a => roots(1)%a)
                if (.not. same_real(c%x, 1.0_dp)) then
                    id = a%real(value_of(c))
                else if (c%q == 1_int64) then
                    id = a%int(c%p)
                else
                    id = a%rat(c%p, c%q)
                end if
            end associate
        end function number

        recursive integer function value_node(v) result(id)
            integer, intent(in) :: v
            integer, allocatable :: args(:)
            character(12) :: name
            integer :: k, base

            if (node(v) > 0) then
                id = node(v)
                return
            end if
            associate (a => roots(1)%a)
                select case (g%v(v)%kind)
                case (LEAF)
                    id = g%v(v)%id
                case (SUM_OF)
                    allocate (args(size(g%v(v)%e)))
                    do k = 1, size(args)
                        args(k) = term_node(g%v(v)%e(k))
                    end do
                    id = a%add(args)
                case (PRODUCT_OF)
                    allocate (args(size(g%v(v)%e)))
                    do k = 1, size(args)
                        base = g%v(v)%e(k)%v
                        if (g%v(base)%kind == RECIPROCAL .and. uses(base) == 1 .and. &
                            node(base) == 0) then
                            ! A single use reads as a quotient.
                            args(k) = a%pow(value_node(g%v(base)%e(1)%v), &
                                a%int(-int(g%v(v)%n(k), int64)))
                        else
                            args(k) = a%pow(value_node(base), a%int(int(g%v(v)%n(k), int64)))
                        end if
                    end do
                    if (size(args) == 1) then
                        id = args(1)
                    else
                        id = a%mul(args)
                    end if
                case (RECIPROCAL)
                    id = a%pow(value_node(g%v(v)%e(1)%v), a%int(-1_int64))
                case (SCALED)
                    id = edge_node(g%v(v)%e(1))
                case default
                    allocate (args(size(g%v(v)%e)))
                    do k = 1, size(args)
                        args(k) = edge_node(g%v(v)%e(k))
                    end do
                    if (a%kind_of(g%v(v)%id) == NK_POW) then
                        id = a%pow(args(1), args(2))
                    else
                        id = a%func(chars(a%name_of(g%v(v)%id)), args)
                    end if
                end select
                if (g%v(v)%shareable .and. (uses(v) > 1 .or. any(constants == id))) then
                    n = n + 1
                    out%definitions(n) = id
                    write (name, "(a,i0)") "%", n
                    id = a%sym(trim(name))
                    out%symbols(n) = id
                end if
            end associate
            node(v) = id
        end function value_node
    end subroutine lower

    !> In c*a*x and c*b*x the multiple c*x is computed once. That moves a
    !> coefficient into a product whose readers all use it with that same one.
    subroutine absorb_coefficients(g)
        type(graph_t), intent(inout) :: g
        integer, allocatable :: uses(:)
        type(coef_t), allocatable :: scale(:)
        logical, allocatable :: movable(:)
        type(tally_t) :: tally
        type(value_t) :: multiple
        integer(int64) :: key(3)
        integer :: k, j, at, f, f_scaled, pass, n_old
        integer, parameter :: MAX_PASSES = 100

        do pass = 1, MAX_PASSES
            call count_uses(g, uses)
            n_old = g%n
            if (allocated(scale)) deallocate (scale, movable)
            allocate (scale(n_old), movable(n_old))
            movable = .true.
            scale%p = 0_int64
            do k = 1, n_old
                if (uses(k) == 0 .or. .not. allocated(g%v(k)%e)) cycle
                do j = 1, size(g%v(k)%e)
                    call note(g%v(k)%e(j))
                end do
                if (g%v(k)%kind == SCALED) movable(g%v(k)%e(1)%v) = .false.
            end do
            do k = 1, size(g%roots)
                call note(g%roots(k))
            end do
            call tally_reset(tally, 64)
            do k = 1, n_old
                if (uses(k) == 0) cycle
                if (.not. carries(k)) cycle
                do j = 1, size(g%v(k)%e)
                    key = scaled_key(scale(k), g%v(k)%e(j)%v)
                    call add_key(tally, key)
                end do
            end do
            if (tally%n == 0) return
            at = maxloc(tally%count(:tally%n), 1)
            if (tally%count(at) < 2) return
            f = int(tally%key(1, at))
            multiple%kind = SCALED
            do k = 1, n_old
                if (uses(k) == 0) cycle
                if (.not. carries(k)) cycle
                if (all(scaled_key(scale(k), f) == tally%key(:, at))) then
                    j = findloc(g%v(k)%e%v, f, 1)
                    if (j == 0) cycle
                    multiple%e = [edge_t(scale(k), f)]
                    ! Interning may move the values, so it comes first.
                    f_scaled = intern(g, multiple)
                    call take(g%v(k), j, f_scaled)
                    scale(k)%q = 0_int64
                end if
            end do
            do k = 1, n_old
                if (uses(k) == 0 .or. .not. allocated(g%v(k)%e)) cycle
                do j = 1, size(g%v(k)%e)
                    call drop(g%v(k)%e(j))
                end do
            end do
            do k = 1, size(g%roots)
                call drop(g%roots(k))
            end do
            call rehash(g)
        end do
    contains
        subroutine note(e)
            type(edge_t), intent(in) :: e

            if (e%v == ONE .or. e%v > n_old) return
            if (scale(e%v)%p == 0_int64) then
                scale(e%v) = magnitude(e%c)
            else if (.not. same_magnitude(scale(e%v), e%c)) then
                movable(e%v) = .false.
            end if
        end subroutine note

        logical function carries(k)
            integer, intent(in) :: k
            carries = .false.
            if (g%v(k)%kind /= PRODUCT_OF .or. .not. movable(k)) return
            if (scale(k)%p == 0_int64 .or. scale(k)%q == 0_int64) return
            carries = .not. is_unit(scale(k))
        end function carries

        !> The readers of a product that took its coefficient drop theirs.
        subroutine drop(e)
            type(edge_t), intent(inout) :: e

            if (e%v == ONE .or. e%v > n_old) return
            if (scale(e%v)%q == 0_int64) e%c = coef_t(p=sign(1_int64, e%c%p))
        end subroutine drop

        !> One power of factor j becomes the multiple.
        subroutine take(v, j, multiple)
            type(value_t), intent(inout) :: v
            integer, intent(in) :: j, multiple
            type(edge_t), allocatable :: e(:)
            integer, allocatable :: n(:)

            n = v%n
            n(j) = n(j) - 1
            e = [pack(v%e, n > 0), edge_t(coef_t(), multiple)]
            n = [pack(n, n > 0), 1]
            call sort_edges(e, n)
            v%e = e
            v%n = n
        end subroutine take
    end subroutine absorb_coefficients

    pure function scaled_key(c, v) result(key)
        type(coef_t), intent(in) :: c
        integer, intent(in) :: v
        integer(int64) :: key(3)
        key = [int(v, int64), abs(c%p)*LARGEST + c%q, transfer(c%x, 0_int64)]
    end function scaled_key

    !> A multiple c*v with several readers becomes a value of its own.
    subroutine share_multiples(g)
        type(graph_t), intent(inout) :: g
        type(tally_t) :: tally
        type(value_t) :: multiple
        integer, allocatable :: uses(:), made(:)
        integer :: k, j, n_old, at

        call count_uses(g, uses)
        n_old = g%n
        call tally_reset(tally, 64)
        do k = 1, n_old
            if (uses(k) == 0 .or. .not. allocated(g%v(k)%e)) cycle
            do j = 1, size(g%v(k)%e)
                call note(g%v(k)%e(j))
            end do
        end do
        do k = 1, size(g%roots)
            call note(g%roots(k))
        end do
        ! Interning may move the values, so it comes before their change.
        allocate (made(tally%n), source=0)
        do k = 1, tally%n
            if (tally%count(k) < 2) cycle
            multiple%kind = SCALED
            multiple%e = [edge_t(coef_t(p=tally%key(2, k)/LARGEST, &
                q=modulo(tally%key(2, k), LARGEST), x=transfer(tally%key(3, k), 1.0_dp)), &
                int(tally%key(1, k)))]
            made(k) = intern(g, multiple)
        end do
        do k = 1, n_old
            if (g%v(k)%kind == SCALED) cycle
            if (uses(k) == 0 .or. .not. allocated(g%v(k)%e)) cycle
            do j = 1, size(g%v(k)%e)
                call replace(g%v(k)%e(j))
            end do
        end do
        do k = 1, size(g%roots)
            call replace(g%roots(k))
        end do
    contains
        pure logical function counts(e)
            type(edge_t), intent(in) :: e
            counts = e%v /= ONE .and. .not. is_unit(e%c)
        end function counts

        subroutine note(e)
            type(edge_t), intent(in) :: e
            if (counts(e)) call add_key(tally, scaled_key(e%c, e%v))
        end subroutine note

        subroutine replace(e)
            type(edge_t), intent(inout) :: e
            integer(int64) :: key(3)

            if (.not. counts(e)) return
            key = scaled_key(e%c, e%v)
            do at = 1, tally%n
                if (all(tally%key(:, at) == key)) exit
            end do
            if (made(at) == 0) return
            e = edge_t(coef_t(p=sign(1_int64, e%c%p)), made(at))
        end subroutine replace
    end subroutine share_multiples
end module fortsym_optimize
