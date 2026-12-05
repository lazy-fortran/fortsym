program doc_geometry
    use fortsym
    implicit none
    type(expr_t) :: r, theta, z, position(chart_dim), g(chart_dim, chart_dim), f
    type(chart_t) :: cylindrical
    integer :: i, j

    call symbols("r theta z", r, theta, z)
    position = [r*cos(theta), r*sin(theta), z]
    cylindrical = make_chart(coords(r, theta, z), position)

    g = metric_covariant(cylindrical)
    do i = 1, chart_dim
        print '(a, i0, a, 3(dt, :, ", "))', "g(", i, ", :) = ", &
            (simplify(g(i, j)), j = 1, chart_dim)
    end do
    print '(a, dt)', "sqrt(g)     = ", simplify(sqrtg(cylindrical))
    f = r**2*cos(theta)
    print '(a, dt)', "laplacian(r**2 cos(theta)) = ", &
        simplify(laplacian(cylindrical, f))
end program doc_geometry
