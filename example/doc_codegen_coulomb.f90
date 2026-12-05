program doc_codegen_coulomb
    use fortsym
    use fortsym_products, only: jvp
    implicit none
    type(expr_t) :: d(3), g, r, dd(3), dg, force(4)

    call symbols("dx dy dz g", d(1), d(2), d(3), g)
    call symbols("ddx ddy ddz dg", dd(1), dd(2), dd(3), dg)
    r = sqrt(d(1)**2 + d(2)**2 + d(3)**2)
    force = [g*d/r**3, g/r]

    write (*, '(a)') kernel("coulomb_pair", force, args=[d, g], &
        outputs="fx fy fz potential")
    write (*, '(a)') kernel("coulomb_pair_jvp", jvp(force, [d, g], [dd, dg]), &
        args=[d, g, dd, dg], outputs="dfx dfy dfz dpotential")
end program doc_codegen_coulomb
