program doc_codegen_coulomb
    use fortsym
    use fortsym_products, only: jvp
    implicit none
    type(expr_t) :: x(3), g, r2, roots(4), tangents(4), derivatives(4)
    type(kernel_spec_t) :: spec
    integer :: j

    call symbols("dx dy dz g", x(1), x(2), x(3), g)
    r2 = x(1)**2 + x(2)**2 + x(3)**2
    do j = 1, 3
        roots(j) = g*x(j)/(r2*sqrt(r2))
    end do
    roots(4) = g/sqrt(r2)

    spec%name = str("coulomb_pair")
    spec%generator = str("doc_codegen_coulomb")
    spec%args = [str("dx"), str("dy"), str("dz"), str("g")]
    spec%outputs = [str("fx"), str("fy"), str("fz"), str("potential")]
    print '(a)', chars(emit_kernel(roots, spec))

    call symbols("ddx ddy ddz dg", tangents(1), tangents(2), tangents(3), tangents(4))
    derivatives = jvp(roots, [x, g], tangents)
    spec%name = str("coulomb_pair_jvp")
    spec%args = [spec%args, str("ddx"), str("ddy"), str("ddz"), str("dg")]
    spec%outputs = [str("dfx"), str("dfy"), str("dfz"), str("dpotential")]
    print '(a)', chars(emit_kernel(derivatives, spec))
end program doc_codegen_coulomb
