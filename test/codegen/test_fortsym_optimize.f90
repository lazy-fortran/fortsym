program test_fortsym_optimize
    ! Operation counts of the optimizer against minima known by hand. An
    ! addition or multiplication costs one, a division ten. The value is
    ! checked by emit_kernel, which evaluates the printed statements and the
    ! original expressions in real128 and refuses a difference.
    use fortsym_arena, only: arena_t
    use fortsym_expr, only: expr_t, sym, func, operator(+), operator(-), operator(*), &
        operator(/), operator(**)
    use fortsym_kernel, only: kernel_spec_t, emit_kernel
    use fortsym_optimize, only: program_cost
    use fortsym_string, only: str_t, str, chars
    implicit none
    type(arena_t), target :: arena
    type(expr_t) :: a, b, c, d, x, y
    integer :: failures = 0

    call arena%init()
    a = sym(arena, 'a'); b = sym(arena, 'b'); c = sym(arena, 'c')
    d = sym(arena, 'd'); x = sym(arena, 'x'); y = sym(arena, 'y')

    call check('partial product', [a*b*c, a*b*d], 3)
    call check('partial sum', [a + b + c, a + b + d], 3)
    call check('sum and its negative', [(a - b)*x, (b - a)*y], 3)
    call check('two common factors', [a*x + b*x + a*y + b*y], 3)
    call check('existing cofactor', [a + b, a*x*y + b*x*y], 3)
    call check('reciprocal of a product', [x/(a*b), y/a, d/b], 24)
    call check('one division for powers', [x/a, y/a**2, d/a**3], 15)
    call check('no division saved across a zero', [1/(a*b), x/a], 21)
    ! A square beside single powers of its base: replacing a power that is
    ! not there once made the rewriting run forever.
    call check('square and single powers', [a**2*b, a*c, a**2*c, a**4*d], 6)
    call check_import()
    call check_grouping()
    if (failures > 0) error stop 1
    print '(a)', 'PASS: optimizer reaches the known operation counts'
contains
    subroutine check(label, roots, minimum)
        character(*), intent(in) :: label
        type(expr_t), intent(in) :: roots(:)
        integer, intent(in) :: minimum
        type(kernel_spec_t) :: spec
        type(str_t) :: source
        character(:), allocatable :: message
        logical :: ok
        integer :: k, cost

        cost = program_cost(roots)
        spec%name = str('kernel_of_test')
        spec%args = [str('a'), str('b'), str('c'), str('d'), str('x'), str('y')]
        allocate (spec%outputs(size(roots)))
        do k = 1, size(roots)
            spec%outputs(k) = str('r'//achar(48 + k))
        end do
        source = emit_kernel(roots, spec, ok, message=message)
        if (ok .and. cost == minimum) return
        failures = failures + 1
        print '(3a,i0,a,i0,2a)', 'FAIL ', label, ': cost ', cost, ' instead of ', minimum, &
            '; ', message
        print '(a)', chars(source)
    end subroutine check
    !> A special function that only a temporary calls still needs its import.
    subroutine check_import()
        type(kernel_spec_t) :: spec
        character(:), allocatable :: source
        type(expr_t) :: k

        k = func('elliptic_k', [x])
        spec%name = str('kernel_of_test')
        spec%args = [str('a'), str('b'), str('x')]
        spec%outputs = [str('r1'), str('r2')]
        source = chars(emit_kernel([a*k, b*k], spec))
        if (index(source, 'only: ellip_k') > 0) return
        failures = failures + 1
        print '(a)', 'FAIL import of a special function', source
    end subroutine check_import

    !> The bracket of a - (b - x) survives: with b = x = 1e20 the sum of the three
    !> terms from the left is zero.
    subroutine check_grouping()
        type(kernel_spec_t) :: spec
        character(:), allocatable :: source

        spec%name = str('kernel_of_test')
        spec%args = [str('a'), str('b'), str('c'), str('x')]
        spec%outputs = [str('r1')]
        source = chars(emit_kernel([c*(a - (b - x))], spec))
        if (index(source, 'a - (b - x)') > 0 .or. index(source, 'a + (x - b)') > 0) return
        failures = failures + 1
        print '(a)', 'FAIL grouping of a sum', source
    end subroutine check_grouping
end program test_fortsym_optimize
