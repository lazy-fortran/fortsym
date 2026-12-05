module fortsym_eigen
    !! Exact linear algebra on matrices of expressions: Gauss-Jordan
    !! elimination with proved pivots, null spaces, the characteristic
    !! polynomial by Faddeev-LeVerrier, eigenvalues with multiplicities,
    !! eigenvectors, diagonalisation, the Jordan form, and the LU, QR and
    !! Cholesky decompositions.
    !!
    !! An entry is a pivot only when it is proved nonzero: by simplification,
    !! by the engine's zero test, or for a closed number by its numeric value.
    !! An entry whose zero test is undecided stops the elimination with a
    !! refusal rather than guessing a rank.
    use, intrinsic :: iso_fortran_env, only: int64, dp => real64
    use fortsym_arena, only: NK_SYM
    use fortsym_expr, only: expr_t, num, sqrt, operator(+), operator(-), &
        operator(*), operator(/), operator(**), operator(==)
    use fortsym_numeric, only: numeric_value
    use fortsym_polysolve, only: solve_polynomial
    use fortsym_solve_adapter, only: calculate_solve
    use fortsym_diff, only: diff
    use fortsym_subs, only: subs
    use fortsym_engine, only: engine_result_t, VERDICT_TRUE, VERDICT_FALSE
    use fortsym_engine_native, only: native_engine_t
    implicit none
    private

    public :: matrix_rref, matrix_nullspace, matrix_charpoly, matrix_eigenvalues, &
        matrix_eigenvectors, matrix_diagonalize, matrix_jordan, matrix_lu, matrix_qr, &
        matrix_cholesky

    integer, parameter :: ZERO = 0, NONZERO = 1, UNDECIDED = 2

contains

    !> Reduced row echelon form; pivots(k) is the column of the k-th pivot.
    subroutine matrix_rref(engine, m, r, pivots, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: m(:, :)
        type(expr_t), allocatable, intent(out) :: r(:, :)
        integer, allocatable, intent(out) :: pivots(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: swap(:)
        type(expr_t) :: factor
        integer :: rows, cols, row, col, i, found, state

        r = m
        rows = size(m, 1)
        cols = size(m, 2)
        allocate (pivots(0))
        ok = .false.
        why = ""
        row = 1
        do col = 1, cols
            if (row > rows) exit
            found = 0
            do i = row, rows
                r(i, col) = simplified(engine, r(i, col))
                state = zero_state(engine, r(i, col))
                if (state == UNDECIDED) then
                    why = "an entry cannot be decided zero or nonzero"
                    return
                end if
                if (state == NONZERO) then
                    found = i
                    exit
                end if
            end do
            if (found == 0) cycle
            if (found /= row) then
                swap = r(row, :)
                r(row, :) = r(found, :)
                r(found, :) = swap
            end if
            factor = r(row, col)
            do i = col, cols
                r(row, i) = simplified(engine, r(row, i)/factor)
            end do
            do i = 1, rows
                if (i == row) cycle
                factor = r(i, col)
                if (factor == num(factor%a, 0)) cycle
                r(i, :) = simplified_row(engine, r(i, :) - factor*r(row, :))
            end do
            pivots = [pivots, col]
            row = row + 1
        end do
        ok = .true.
    end subroutine matrix_rref

    !> A basis of {v : m v = 0}, as columns.
    subroutine matrix_nullspace(engine, m, basis, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: m(:, :)
        type(expr_t), allocatable, intent(out) :: basis(:, :)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: r(:, :)
        integer, allocatable :: pivots(:)
        integer :: cols, free, j, k, count

        cols = size(m, 2)
        call matrix_rref(engine, m, r, pivots, ok, why)
        if (.not. ok) return
        allocate (basis(cols, cols - size(pivots)))
        count = 0
        do free = 1, cols
            if (any(pivots == free)) cycle
            count = count + 1
            do j = 1, cols
                basis(j, count) = num(m(1, 1)%a, 0)
            end do
            basis(free, count) = num(m(1, 1)%a, 1)
            do k = 1, size(pivots)
                basis(pivots(k), count) = simplified(engine, -r(k, free))
            end do
        end do
    end subroutine matrix_nullspace

    !> det(x*I - m) by Faddeev-LeVerrier: with M_0 = 0 and c_n = 1,
    !> M_k = m*M_(k-1) + c_(n-k+1)*I and c_(n-k) = -trace(m*M_k)/k.
    function matrix_charpoly(engine, m, x) result(p)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: m(:, :), x
        type(expr_t) :: p
        type(expr_t), allocatable :: mk(:, :), product(:, :), c(:)
        type(expr_t) :: trace
        integer :: n, k, i

        n = size(m, 1)
        allocate (c(0:n))
        c(n) = num(x%a, 1)
        mk = identity(x, n)
        mk = mk*num(x%a, 0)
        do k = 1, n
            mk = matmul_expr(engine, m, mk)
            do i = 1, n
                mk(i, i) = mk(i, i) + c(n - k + 1)
            end do
            mk = simplified_matrix(engine, mk)
            product = matmul_expr(engine, m, mk)
            trace = num(x%a, 0)
            do i = 1, n
                trace = trace + product(i, i)
            end do
            c(n - k) = simplified(engine, -trace/k)
        end do
        p = num(x%a, 0)
        do k = 0, n
            p = p + c(k)*x**k
        end do
        p = expanded(engine, p)
    end function matrix_charpoly

    !> The distinct eigenvalues and their algebraic multiplicities.
    subroutine matrix_eigenvalues(engine, m, x, values, multiplicities, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: m(:, :), x
        type(expr_t), allocatable, intent(out) :: values(:)
        integer, allocatable, intent(out) :: multiplicities(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: roots(:)
        type(expr_t) :: p, derivative
        integer :: k, j, count

        allocate (values(0), multiplicities(0))
        if (size(m, 1) /= size(m, 2)) then
            ok = .false.
            why = "eigenvalues need a square matrix"
            return
        end if
        p = matrix_charpoly(engine, m, x)
        call solve_polynomial(x%a, p, x, roots, ok, why)
        if (ok) then
            do k = 1, size(roots)
                do j = 1, size(values)
                    if (values(j) == roots(k)) then
                        multiplicities(j) = multiplicities(j) + 1
                        exit
                    end if
                end do
                if (j > size(values)) then
                    values = [values, roots(k)]
                    multiplicities = [multiplicities, 1]
                end if
            end do
            return
        end if
        ! Symbolic entries: distinct roots, and the multiplicity of r as the
        ! order of the first derivative of p that does not vanish at r.
        call calculate_solve(x%a, engine, p, x, roots, count, ok, why)
        if (.not. ok) then
            why = "the characteristic polynomial has no closed-form roots ("//why//")"
            return
        end if
        do k = 1, count
            values = [values, roots(k)]
            j = 1
            derivative = diff(p, x)
            do while (j < size(m, 1))
                if (.not. (simplified(engine, subs(derivative, x, roots(k))) == &
                    num(x%a, 0))) exit
                j = j + 1
                derivative = diff(derivative, x)
            end do
            multiplicities = [multiplicities, j]
        end do
    end subroutine matrix_eigenvalues

    !> Eigenvectors as columns, values(k) the eigenvalue of column k.
    subroutine matrix_eigenvectors(engine, m, x, vectors, values, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: m(:, :), x
        type(expr_t), allocatable, intent(out) :: vectors(:, :), values(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: eigenvalues(:), basis(:, :)
        integer, allocatable :: multiplicities(:)
        integer :: n, k, j

        n = size(m, 1)
        allocate (vectors(n, 0), values(0))
        call matrix_eigenvalues(engine, m, x, eigenvalues, multiplicities, ok, why)
        if (.not. ok) return
        do k = 1, size(eigenvalues)
            call matrix_nullspace(engine, shifted(m, eigenvalues(k)), basis, ok, why)
            if (.not. ok) return
            if (size(basis, 2) == 0) then
                ok = .false.
                why = "an eigenvalue without eigenvector: the elimination missed a zero"
                return
            end if
            do j = 1, size(basis, 2)
                vectors = reshape([vectors, basis(:, j)], [n, size(vectors, 2) + 1])
                values = [values, eigenvalues(k)]
            end do
        end do
    end subroutine matrix_eigenvectors

    !> m = p*d*p**(-1) with d diagonal, or a refusal when m is defective.
    subroutine matrix_diagonalize(engine, m, x, p, d, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: m(:, :), x
        type(expr_t), allocatable, intent(out) :: p(:, :), d(:, :)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: values(:)
        integer :: n, k

        n = size(m, 1)
        call matrix_eigenvectors(engine, m, x, p, values, ok, why)
        if (.not. ok) return
        if (size(p, 2) /= n) then
            ok = .false.
            why = "the matrix is not diagonalisable: it has fewer eigenvectors than rows"
            return
        end if
        d = identity(x, n)
        do k = 1, n
            d(:, k) = num(x%a, 0)
            d(k, k) = values(k)
        end do
    end subroutine matrix_diagonalize

    !> m = p*j*p**(-1) with j in Jordan form. For each eigenvalue r with
    !> N = m - r*I, chains v, N v, ..., N**(k-1) v start from vectors of
    !> null(N**k) outside null(N**(k-1)) and the chains collected so far.
    subroutine matrix_jordan(engine, m, x, p, j, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: m(:, :), x
        type(expr_t), allocatable, intent(out) :: p(:, :), j(:, :)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: values(:), nmat(:, :), power(:, :), kernel(:, :)
        type(expr_t), allocatable :: lower(:, :), collected(:, :), chain(:, :), v(:)
        integer, allocatable :: multiplicities(:)
        integer :: n, e, k, c, l, column, top, rank_before, rank_after

        n = size(m, 1)
        call matrix_eigenvalues(engine, m, x, values, multiplicities, ok, why)
        if (.not. ok) return
        if (sum(multiplicities) /= n) then
            ok = .false.
            why = "the eigenvalues do not account for every dimension"
            return
        end if
        allocate (p(n, 0))
        j = identity(x, n)
        j = j*num(x%a, 0)
        column = 0
        do e = 1, size(values)
            nmat = shifted(m, values(e))
            ! the smallest power whose null space has the full multiplicity
            power = nmat
            top = 1
            do
                call matrix_nullspace(engine, power, kernel, ok, why)
                if (.not. ok) return
                if (size(kernel, 2) >= multiplicities(e) .or. top >= n) exit
                power = simplified_matrix(engine, matmul_expr(engine, nmat, power))
                top = top + 1
            end do
            allocate (collected(n, 0))
            do k = top, 1, -1
                power = identity(x, n)
                do l = 1, k
                    power = simplified_matrix(engine, matmul_expr(engine, nmat, power))
                end do
                call matrix_nullspace(engine, power, kernel, ok, why)
                if (.not. ok) return
                if (k > 1) then
                    power = identity(x, n)
                    do l = 1, k - 1
                        power = simplified_matrix(engine, matmul_expr(engine, nmat, power))
                    end do
                    call matrix_nullspace(engine, power, lower, ok, why)
                    if (.not. ok) return
                else
                    allocate (lower(n, 0))
                end if
                do c = 1, size(kernel, 2)
                    call span_rank(engine, [lower, collected], n, size(lower, 2) + &
                        size(collected, 2), rank_before, ok, why)
                    if (.not. ok) return
                    call span_rank(engine, [lower, collected, kernel(:, c)], n, &
                        size(lower, 2) + size(collected, 2) + 1, rank_after, ok, why)
                    if (.not. ok) return
                    if (rank_after == rank_before) cycle
                    ! the chain N**(k-1) v, ..., N v, v
                    allocate (chain(n, k))
                    v = kernel(:, c)
                    chain(:, k) = v
                    do l = k - 1, 1, -1
                        v = simplified_vector(engine, matmul_vector(nmat, v))
                        chain(:, l) = v
                    end do
                    collected = reshape([collected, chain], [n, size(collected, 2) + k])
                    p = reshape([p, chain], [n, size(p, 2) + k])
                    do l = 1, k
                        j(column + l, column + l) = values(e)
                        if (l > 1) j(column + l - 1, column + l) = num(x%a, 1)
                    end do
                    column = column + k
                    deallocate (chain)
                end do
                deallocate (lower)
            end do
            deallocate (collected)
        end do
        ok = size(p, 2) == n
        why = ""
        if (.not. ok) why = "the Jordan chains do not span the space"
    end subroutine matrix_jordan

    !> P*m = l*u with l unit lower triangular; perm(i) is the row of m in row
    !> i of P*m. Rows are exchanged only when a pivot is zero.
    subroutine matrix_lu(engine, m, l, u, perm, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: m(:, :)
        type(expr_t), allocatable, intent(out) :: l(:, :), u(:, :)
        integer, allocatable, intent(out) :: perm(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: swap(:)
        type(expr_t) :: factor
        integer :: n, k, i, found, state, t

        n = size(m, 1)
        ok = .false.
        why = ""
        if (n /= size(m, 2)) then
            why = "LU needs a square matrix"
            return
        end if
        u = m
        l = identity(m(1, 1), n)
        perm = [(i, i = 1, n)]
        do k = 1, n
            found = 0
            do i = k, n
                u(i, k) = simplified(engine, u(i, k))
                state = zero_state(engine, u(i, k))
                if (state == UNDECIDED) then
                    why = "a pivot cannot be decided zero or nonzero"
                    return
                end if
                if (state == NONZERO) then
                    found = i
                    exit
                end if
            end do
            if (found == 0) cycle
            if (found /= k) then
                swap = u(k, :)
                u(k, :) = u(found, :)
                u(found, :) = swap
                swap = l(k, :k - 1)
                l(k, :k - 1) = l(found, :k - 1)
                l(found, :k - 1) = swap
                t = perm(k)
                perm(k) = perm(found)
                perm(found) = t
            end if
            do i = k + 1, n
                factor = simplified(engine, u(i, k)/u(k, k))
                l(i, k) = factor
                u(i, :) = simplified_row(engine, u(i, :) - factor*u(k, :))
            end do
        end do
        ok = .true.
    end subroutine matrix_lu

    !> m = q*r by Gram-Schmidt with the real dot product; the columns of m
    !> must be linearly independent.
    subroutine matrix_qr(engine, m, q, r, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: m(:, :)
        type(expr_t), allocatable, intent(out) :: q(:, :), r(:, :)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: v(:)
        type(expr_t) :: norm
        integer :: rows, cols, i, k

        rows = size(m, 1)
        cols = size(m, 2)
        ok = .false.
        why = ""
        allocate (q(rows, cols), r(cols, cols))
        do k = 1, cols
            do i = 1, cols
                r(i, k) = num(m(1, 1)%a, 0)
            end do
        end do
        do k = 1, cols
            v = m(:, k)
            do i = 1, k - 1
                r(i, k) = simplified(engine, dot(q(:, i), m(:, k)))
                v = v - r(i, k)*q(:, i)
            end do
            v = simplified_vector(engine, v)
            norm = simplified(engine, sqrt(dot(v, v)))
            if (zero_state(engine, norm) /= NONZERO) then
                why = "the columns are linearly dependent"
                return
            end if
            r(k, k) = norm
            q(:, k) = simplified_vector(engine, v/norm)
        end do
        ok = .true.
    end subroutine matrix_qr

    !> m = l*l**T for a symmetric m with positive pivots.
    subroutine matrix_cholesky(engine, m, l, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: m(:, :)
        type(expr_t), allocatable, intent(out) :: l(:, :)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t) :: s
        integer :: n, i, j, k

        n = size(m, 1)
        ok = .false.
        why = ""
        if (n /= size(m, 2)) then
            why = "Cholesky needs a square matrix"
            return
        end if
        do i = 1, n
            do j = 1, i - 1
                if (.not. (simplified(engine, m(i, j) - m(j, i)) == num(m(1, 1)%a, 0))) then
                    why = "Cholesky needs a symmetric matrix"
                    return
                end if
            end do
        end do
        l = identity(m(1, 1), n)
        l = l*num(m(1, 1)%a, 0)
        do j = 1, n
            s = m(j, j)
            do k = 1, j - 1
                s = s - l(j, k)**2
            end do
            s = simplified(engine, s)
            if (zero_state(engine, s) /= NONZERO) then
                why = "a pivot of the Cholesky factorisation vanishes"
                return
            end if
            l(j, j) = simplified(engine, sqrt(s))
            do i = j + 1, n
                s = m(i, j)
                do k = 1, j - 1
                    s = s - l(i, k)*l(j, k)
                end do
                l(i, j) = simplified(engine, s/l(j, j))
            end do
        end do
        ok = .true.
    end subroutine matrix_cholesky

    ! --------------------------------------------------------------- helpers

    integer function zero_state(engine, e) result(state)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: e
        type(engine_result_t) :: verdict
        real(dp) :: v
        logical :: known
        character(:), allocatable :: why
        state = ZERO
        if (e == num(e%a, 0)) return
        verdict = engine%zero_test(e)
        if (verdict%ok .and. verdict%verdict == VERDICT_TRUE) return
        state = NONZERO
        if (verdict%ok .and. verdict%verdict == VERDICT_FALSE) return
        ! A closed number far from zero is nonzero; one near zero is undecided.
        call numeric_value(e, v, known, why)
        if (known .and. abs(v) > 1.0e-8_dp) return
        if (.not. known) then
            ! Symbolic entries with free symbols: nonzero as an expression.
            if (has_symbol(e)) return
        end if
        state = UNDECIDED
    end function zero_state

    recursive logical function has_symbol(e) result(yes)
        type(expr_t), intent(in) :: e
        integer :: k
        yes = e%kind() == NK_SYM
        if (yes) return
        do k = 1, e%nargs()
            if (has_symbol(e%arg(k))) then
                yes = .true.
                return
            end if
        end do
    end function has_symbol

    subroutine span_rank(engine, flat, n, count, r, ok, why)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: flat(:)
        integer, intent(in) :: n, count
        integer, intent(out) :: r
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(expr_t), allocatable :: reduced(:, :)
        integer, allocatable :: pivots(:)
        r = 0
        ok = .true.
        why = ""
        if (count == 0) return
        call matrix_rref(engine, reshape(flat, [n, count]), reduced, pivots, ok, why)
        r = size(pivots)
    end subroutine span_rank

    function identity(like, n) result(id)
        type(expr_t), intent(in) :: like
        integer, intent(in) :: n
        type(expr_t) :: id(n, n)
        integer :: i, k
        do k = 1, n
            do i = 1, n
                id(i, k) = num(like%a, 0)
            end do
            id(k, k) = num(like%a, 1)
        end do
    end function identity

    function shifted(m, value) result(out)
        type(expr_t), intent(in) :: m(:, :), value
        type(expr_t) :: out(size(m, 1), size(m, 2))
        integer :: i
        out = m
        do i = 1, size(m, 1)
            out(i, i) = m(i, i) - value
        end do
    end function shifted

    function matmul_expr(engine, a, b) result(c)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: a(:, :), b(:, :)
        type(expr_t) :: c(size(a, 1), size(b, 2))
        integer :: i, k, l
        do k = 1, size(b, 2)
            do i = 1, size(a, 1)
                c(i, k) = num(a(1, 1)%a, 0)
                do l = 1, size(a, 2)
                    c(i, k) = c(i, k) + a(i, l)*b(l, k)
                end do
            end do
        end do
    end function matmul_expr

    function matmul_vector(a, v) result(w)
        type(expr_t), intent(in) :: a(:, :), v(:)
        type(expr_t) :: w(size(a, 1))
        integer :: i, l
        do i = 1, size(a, 1)
            w(i) = num(a(1, 1)%a, 0)
            do l = 1, size(a, 2)
                w(i) = w(i) + a(i, l)*v(l)
            end do
        end do
    end function matmul_vector

    function dot(u, v) result(s)
        type(expr_t), intent(in) :: u(:), v(:)
        type(expr_t) :: s
        integer :: i
        s = num(u(1)%a, 0)
        do i = 1, size(u)
            s = s + u(i)*v(i)
        end do
    end function dot

    function simplified(engine, e) result(s)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: e
        type(expr_t) :: s
        type(engine_result_t) :: r
        r = engine%simplify(e)
        s = e
        if (r%ok) s = r%value
    end function simplified

    function expanded(engine, e) result(s)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: e
        type(expr_t) :: s
        type(engine_result_t) :: r
        r = engine%expand(e)
        s = e
        if (r%ok) s = r%value
    end function expanded

    function simplified_row(engine, row) result(out)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: row(:)
        type(expr_t) :: out(size(row))
        integer :: i
        do i = 1, size(row)
            out(i) = simplified(engine, row(i))
        end do
    end function simplified_row

    function simplified_vector(engine, v) result(out)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: v(:)
        type(expr_t) :: out(size(v))
        out = simplified_row(engine, v)
    end function simplified_vector

    function simplified_matrix(engine, m) result(out)
        type(native_engine_t), intent(inout) :: engine
        type(expr_t), intent(in) :: m(:, :)
        type(expr_t) :: out(size(m, 1), size(m, 2))
        integer :: k
        do k = 1, size(m, 2)
            out(:, k) = simplified_row(engine, m(:, k))
        end do
    end function simplified_matrix

end module fortsym_eigen
