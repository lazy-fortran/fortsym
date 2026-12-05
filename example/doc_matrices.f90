program doc_matrices
    use fortsym
    implicit none
    type(expr_t) :: t, m(2, 2), r(2, 3), inverse(2, 2), gram(2, 2)
    integer :: i, j

    call symbols("t", t)
    m = reshape([cos(t), sin(t), -sin(t), cos(t)], [2, 2])
    print '(a, dt)', "det(M)     = ", simplify(det(m))
    inverse = inv(m)
    do i = 1, 2
        print '(a, i0, a, 2(dt, :, ", "))', "inv(M)(", i, ", :) = ", &
            (simplify(inverse(i, j)), j = 1, 2)
    end do
    gram = matmul(m, transpose(m))
    print '(a, 2(dt, :, ", "))', "M M^T(1, :) = ", (simplify(gram(1, j)), j = 1, 2)

    r = reshape([num(1), num(2), num(2), num(4), num(3), num(4)], [2, 3])
    print '(a, i0)', "rank(R)    = ", rank(r)
    print '(a, 3(dt, :, ", "))', "null(R)    = ", nullspace(r)

    m = reshape([num(2), num(1), num(1), num(2)], [2, 2])
    print '(a, dt)', "charpoly(S) = ", charpoly(m, t)
    print '(a, 2(dt, :, ", "))', "eigenvals(S) = ", eigenvals(m)
    print '(a, 4(dt, :, ", "))', "eigenvects(S) = ", eigenvects(m)

end program doc_matrices
