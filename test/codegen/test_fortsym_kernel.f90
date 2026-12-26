program test_fortsym_kernel
    ! Code generation, checked on what the output must *mean* rather than on
    ! what it looks like.
    !
    ! The strongest check here compiles the generated kernel and compares it
    ! numerically against the same expression evaluated another way. A
    ! golden-string test would pin the current formatting and catch nothing
    ! about correctness; this catches a lost sign, a wrong precedence or a
    ! mis-ordered CSE temporary. Golden strings are used only where formatting
    ! itself is the requirement.
    use, intrinsic :: iso_fortran_env, only: int64, real32, real64
    use fortsym_string, only: str, str_t, chars
    use fortsym_algebraic, only: algebraic_from_re_im, algebraic_sqrt
    use fortsym_arena, only: arena_t, NK_FUNC
    use fortsym_expr
    use fortsym_parse, only: parse_expr
    use fortsym_diff, only: partial_derivative, diff
    use fortsym_subs, only: subs
    use fortsym_products, only: jvp, vjp
    use fortsym_kernel
    use fortsym_context, only: context_t
    use fortsym_jet, only: bind, members, listed
    use fortsym_engine, only: engine_result_t
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use fortsym_engine_symengine, only: symengine_engine_t, make_symengine_engine
    implicit none

    integer, parameter :: dp = real64
    character(len=1), parameter :: X_ARGS(1) = [character(len=1) :: "x"]
    character(len=1), parameter :: XY_ARGS(2) = [character(len=1) :: "x", "y"]
    character(len=1), parameter :: ZR_ARGS(2) = [character(len=1) :: "z", "r"]
    character(len=1), parameter :: AB_ARGS(2) = [character(len=1) :: "a", "b"]
    character(len=1), parameter :: XV_ARGS(2) = [character(len=1) :: "x", "v"]
    character(len=1), parameter :: XU_ARGS(2) = [character(len=1) :: "x", "u"]
    character(len=1), parameter :: R_OUT(1) = [character(len=1) :: "r"]
    character(len=3), parameter :: VJP_OUT(1) = [character(len=3) :: "vjp"]
    character(len=5), parameter :: VALUE_OUT(1) = [character(len=5) :: "value"]
    character(len=3), parameter :: JVP_OUT(1) = [character(len=3) :: "jvp"]
    character(len=1), parameter :: Y_OUT(1) = [character(len=1) :: "y"]
    character(len=2), parameter :: R12_OUT(2) = [character(len=2) :: "r1", "r2"]
    integer :: nfail = 0

    call test_repeated_polynomial_derivatives()
    call test_exact_constant_quotients()
    call test_real_constant_quotients_round_once()
    call test_wide_integer_literals()
    call test_cse_finds_sharing()
    call test_cse_skips_atoms()
    call test_cse_policies()
    call test_operation_count_uses_shared_dag()
    call test_operation_cost_record()
    call test_projected_exact_operation_count()
    call test_unrepresentable_exact_is_refused()
    call test_real_algebraic_codegen()
    call test_temporaries_are_declared()
    call test_precision_modes()
    call test_real64_kind_alias_hygiene()
    call test_default_temporary_prefix()
    call test_explicit_regeneration_command()
    call test_generator_revision()
    call test_module_wrapper()
    call test_module_member()
    call test_intrinsic_integer_argument_is_real()
    call test_array_subscript_stays_integer()
    call test_complex_kernel()
    call test_mixed_real_complex_kernel()
    call test_array_shaped_arguments()
    call test_rank_two_array_arguments()
    call test_multi_element_array_output()
    call test_pure_elemental_procedure()
    call test_device_leaf_annotations()
    call test_product_codegen_scales_linearly()
    call test_simplified_negative_product_emission()
    call test_undeclared_symbol_is_refused()
    call test_fortran_symbol_case_is_ignored()
    call test_fortran_symbol_name_boundary()
    call test_pure_procedure()
    call test_ordering_is_topological()
    call test_codegen_is_construction_history_independent()
    call test_line_wrapping()
    call test_long_interface_wrapping()
    call test_snippet_mode()
    call test_temporary_names_avoid_arguments()
    call test_fast_form_is_default()
    call test_fast_form_merges_roots()
    call test_generated_kernel_compiles_and_agrees()
    call test_applied_function_bindings()
    call test_bound_function_arguments_omitted()
    call test_piecewise_kernel_compiles_and_agrees()

    if (nfail == 0) then
        print *, "test_fortsym_kernel: all checks passed"
    else
        print *, "test_fortsym_kernel: ", nfail, " check(s) FAILED"
        error stop 1
    end if

contains

    subroutine test_wide_integer_literals()
        type(arena_t), target :: a
        type(expr_t) :: x, c, roots(4)
        type(kernel_spec_t) :: spec
        type(native_engine_t) :: engine
        type(engine_result_t) :: simplified
        integer :: unit, stat

        call a%init()
        x = sym(a, 'x')
        c = num(a, 29979245800_int64)
        roots = [c*x, x - c*x, x/c, x**(-num(a, 2147483649_int64))]
        engine = make_native_engine(a)
        simplified = engine%simplify(roots(2))
        if (.not. simplified%ok) error stop 'wide integer simplification failed'
        roots(2) = simplified%value
        spec = spec_for('wide_integer_leaf', X_ARGS, &
            [character(2) :: 'r1', 'r2', 'r3', 'r4'])
        spec%openmp_declare_target = .false.
        spec%openacc_routine_seq = .false.
        open (newunit=unit, file='./fortsym_wide_integer.f90', status='replace')
        write (unit, '(a)') chars(emit_kernel(roots, spec))
        write (unit, '(a)') 'program drive_wide_integer'
        write (unit, '(a)') 'use iso_fortran_env, only: real64'
        write (unit, '(a)') 'implicit none'
        write (unit, '(a)') 'real(real64) :: r(4)'
        write (unit, '(a)') 'call wide_integer_leaf(-1.0_real64,r(1),r(2),r(3),r(4))'
        write (unit, '(a)') 'if (r(1) /= -29979245800.0_real64) error stop 1'
        write (unit, '(a)') 'if (r(2) /= 29979245799.0_real64) error stop 2'
        write (unit, '(a)') 'if (abs(r(3)*29979245800.0_real64+1)>1.e-14_real64) error stop 3'
        write (unit, '(a)') 'if (r(4) /= -1.0_real64) error stop 4'
        write (unit, '(a)') 'end program drive_wide_integer'
        close (unit)
        call execute_command_line('gfortran -O2 -o ./fortsym_wide_integer '// &
            './fortsym_wide_integer.f90 > ./fortsym_wide_integer.log 2>&1', exitstat=stat)
        call ok('wide integer kernel compiles', stat == 0)
        if (stat /= 0) return
        call execute_command_line('./fortsym_wide_integer', exitstat=stat)
        call ok('wide coefficient, quotient and odd integer power agree', stat == 0)
    end subroutine test_wide_integer_literals

    subroutine test_real64_kind_alias_hygiene()
        type(arena_t), target :: a
        type(expr_t) :: roots(2), common
        type(kernel_spec_t) :: spec
        integer :: unit, stat

        call a%init()
        open (newunit=unit, file="./fortsym_kind_alias.f90", &
            status="replace", action="write")

        ! Names are legal, including collisions with successive fallback
        ! aliases. Fortran identifiers are case insensitive.
        spec = spec_for("kind_input", &
            [character(17) :: "DP", "fortsym_real64", "FoRtSyM_ReAl64_1"], R_OUT)
        spec%scalar_type = str("real(dp)")
        spec%arg_types = [str("real(kind=DP)"), str("real(dp)"), str("real(dp)")]
        roots(1) = (sym(a, "DP") + sym(a, "fortsym_real64"))* &
            sym(a, "FoRtSyM_ReAl64_1") + rat(a, 1_int64, 8_int64)
        write (unit, "(a)") chars(emit_kernel(roots(:1), spec))

        spec = spec_for("kind_output", X_ARGS, [character(2) :: "DP"])
        roots(1) = sym(a, "x")/num(a, 2) + rat(a, 1_int64, 8_int64)
        write (unit, "(a)") chars(emit_kernel(roots(:1), spec))

        spec = spec_for("dp", X_ARGS, R_OUT)
        roots(1) = sym(a, "x") + rat(a, 1_int64, 8_int64)
        write (unit, "(a)") chars(emit_kernel(roots(:1), spec))

        spec = spec_for("kind_temporary", &
            [character(14) :: "dp", "fortsym_real64", "x"], R12_OUT)
        spec%temp_prefix = str("fortsym_real64_")
        common = sym(a, "dp") + sym(a, "fortsym_real64") + &
            sym(a, "x") + rat(a, 1_int64, 8_int64)
        roots = [common**2, common**3]
        write (unit, "(a)") chars(emit_kernel(roots, spec))

        spec = spec_for("kind_complex", [character(2) :: "dp", "z"], R_OUT)
        spec%scalar_type = str("complex(DP)")
        spec%arg_types = [str("real(dp)"), str("complex(kind=dp)")]
        roots(1) = sym(a, "z")/sym(a, "dp") + rat(a, 1_int64, 8_int64)
        write (unit, "(a)") chars(emit_kernel(roots(:1), spec))

        write (unit, "(a)") "program drive_kind_alias"
        write (unit, "(a)") "  use iso_fortran_env, only: rk => real64"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  real(rk) :: r, s"
        write (unit, "(a)") "  complex(rk) :: z"
        write (unit, "(a)") "  call kind_input(2.0_rk, 3.0_rk, 4.0_rk, r)"
        write (unit, "(a)") "  if (abs(r - 20.125_rk) > 1.e-13_rk) error stop 1"
        write (unit, "(a)") "  call kind_output(3.0_rk, r)"
        write (unit, "(a)") "  if (abs(r - 1.625_rk) > 1.e-13_rk) error stop 2"
        write (unit, "(a)") "  call dp(3.0_rk, r)"
        write (unit, "(a)") "  if (abs(r - 3.125_rk) > 1.e-13_rk) error stop 3"
        write (unit, "(a)") "  call kind_temporary(1.0_rk, 2.0_rk, 3.0_rk, r, s)"
        write (unit, "(a)") "  if (abs(r - 6.125_rk**2) > 1.e-13_rk) error stop 4"
        write (unit, "(a)") "  if (abs(s - 6.125_rk**3) > 1.e-13_rk) error stop 5"
        write (unit, "(a)") &
            "  call kind_complex(2.0_rk, cmplx(2.0_rk, 4.0_rk, rk), z)"
        write (unit, "(a)") &
            "  if (abs(z - cmplx(1.125_rk, 2.0_rk, rk)) > 1.e-13_rk) error stop 6"
        write (unit, "(a)") "end program drive_kind_alias"
        close (unit)
        call execute_command_line( &
            "gfortran -o ./fortsym_kind_alias ./fortsym_kind_alias.f90 "// &
            "> ./fortsym_kind_alias.log 2>&1", wait=.true., exitstat=stat)
        call ok("colliding real64 kind names compile", stat == 0)
        if (stat /= 0) return
        call execute_command_line("./fortsym_kind_alias", &
            wait=.true., exitstat=stat)
        call ok("colliding real64 kind names match independent values", stat == 0)
    end subroutine test_real64_kind_alias_hygiene

    subroutine test_repeated_polynomial_derivatives()
        type(arena_t), target :: a
        type(expr_t) :: x, roots(8), symbolic(1), polynomial
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code, symbolic_code
        integer :: unit, stat, j
        character(2) :: output_name
        logical :: good

        call a%init()
        x = sym(a, "x")
        polynomial = x**2
        roots(1) = diff(diff(polynomial, x), x)
        roots(2) = diff(roots(1), x)
        polynomial = x**4
        roots(3) = diff(diff(diff(diff(polynomial, x), x), x), x)
        roots(4) = diff(roots(3), x)
        roots(5) = diff(diff((2*x + 1)**2, x), x)
        roots(6) = diff(x**num(a, 0), x)
        roots(7) = diff(x**num(a, 1), x)
        roots(8) = diff(diff(diff(x**num(a, 3), x), x), x)
        spec%name = str("repeated_polynomial_derivatives")
        allocate (spec%args(1), spec%outputs(8))
        spec%args(1) = str("x")
        do j = 1, 8
            write (output_name, '(a,i1)') "r", j
            spec%outputs(j) = str(output_name)
        end do
        spec%openmp_declare_target = .false.
        spec%openacc_routine_seq = .false.
        code = chars(emit_kernel(roots, spec, good))
        call ok("repeated polynomial derivatives emit", good)
        if (.not. good) return
        symbolic(1) = diff(x**x, x)
        spec%name = str("symbolic_exponent_derivative")
        deallocate (spec%outputs)
        allocate (spec%outputs(1))
        spec%outputs(1) = str("r")
        symbolic_code = chars(emit_kernel(symbolic, spec, good))
        call ok("symbolic exponent derivative emits", good)
        if (.not. good) return
        open (newunit=unit, file="./fortsym_polynomial_derivatives.f90", &
            status="replace", action="write")
        write (unit, '(a)') code
        write (unit, '(a)') symbolic_code
        write (unit, '(a)') "program drive_polynomial_derivatives"
        write (unit, '(a)') "use, intrinsic :: iso_fortran_env, only: real64"
        write (unit, '(a)') "use, intrinsic :: ieee_arithmetic, only: ieee_is_finite"
        write (unit, '(a)') "implicit none"
        write (unit, '(a)') "real(real64) :: x, r(8), value, expected"
        write (unit, '(a)') "integer :: k"
        write (unit, '(a)') "do k=-1,1"
        write (unit, '(a)') "x=real(k,real64)"
        write (unit, '(a)') "call repeated_polynomial_derivatives(x,r(1),r(2),"// &
            "r(3),r(4),r(5),r(6),r(7),r(8))"
        write (unit, '(a)') "if (.not. all(ieee_is_finite(r))) error stop 1"
        write (unit, '(a)') "if (maxval(abs(r - &"
        write (unit, '(a)') &
            "[2.0_real64,0.0_real64,24.0_real64,0.0_real64,8.0_real64,"// &
            "0.0_real64,1.0_real64,6.0_real64])) &"
        write (unit, '(a)') "> 1.0e-13_real64) error stop 2"
        write (unit, '(a)') "end do"
        write (unit, '(a)') "do k=1,4"
        write (unit, '(a)') "x=0.5_real64*real(k,real64)"
        write (unit, '(a)') "call symbolic_exponent_derivative(x,value)"
        write (unit, '(a)') "expected=x**x*(log(x)+1.0_real64)"
        write (unit, '(a)') "if (.not. ieee_is_finite(value)) error stop 3"
        write (unit, '(a)') "if(abs(value-expected)>1.0e-13_real64) error stop 4"
        write (unit, '(a)') "end do"
        write (unit, '(a)') "end program drive_polynomial_derivatives"
        close (unit)
        call execute_command_line("gfortran -O2 -fno-fast-math "// &
            "-ffp-contract=off -o ./fortsym_polynomial_derivatives "// &
            "./fortsym_polynomial_derivatives.f90 "// &
            "> ./fortsym_polynomial_derivatives.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("repeated polynomial derivatives compile", stat == 0)
        if (stat /= 0) return
        call execute_command_line("./fortsym_polynomial_derivatives "// &
            ">> ./fortsym_polynomial_derivatives.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("literal-exponent derivatives retain real domains and exact values", &
            stat == 0)
    end subroutine test_repeated_polynomial_derivatives

    subroutine test_exact_constant_quotients()
        type(arena_t), target :: a
        type(expr_t) :: x, primitive, mass, roots(6)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code, input_kind, output_kind, command, tolerance
        integer :: unit, stat, precision, level, flags
        logical :: good

        call a%init()
        x = sym(a, "x")
        primitive = 3*(x - x**3/3)/4
        mass = subs(primitive, x, num(a, 1)) - subs(primitive, x, num(a, -1))
        roots(1) = num(a, 1)/num(a, 3)
        roots(2) = mass
        roots(3) = mass*x
        roots(4) = diff(x*roots(1), x)
        roots(5) = num(a, 2)/(num(a, -2)**3)
        roots(6) = num(a, 2)/(num(a, 1) + num(a, 2))
        spec%name = str("exact_constant_quotients")
        allocate (spec%args(1), spec%outputs(6))
        spec%args(1) = str("x")
        spec%outputs(1) = str("r1")
        spec%outputs(2) = str("r2")
        spec%outputs(3) = str("r3")
        spec%outputs(4) = str("r4")
        spec%outputs(5) = str("r5")
        spec%outputs(6) = str("r6")
        spec%openmp_declare_target = .false.
        spec%openacc_routine_seq = .false.
        do precision = PRECISION_REAL64, PRECISION_MIXED
            spec%precision = precision
            input_kind = "real64"
            if (precision /= PRECISION_REAL64) input_kind = "real32"
            tolerance = "1.0e-14_real64"
            if (precision /= PRECISION_REAL64) tolerance = "1.0e-7_real64"
            output_kind = "real64"
            if (precision == PRECISION_REAL32) output_kind = "real32"
            do level = CSE_NONE, CSE_FULL, CSE_FULL - CSE_NONE
                spec%cse_level = level
                code = chars(emit_kernel(roots, spec, good))
                call ok("constant quotient kernel emits", good)
                if (.not. good) cycle
                open (newunit=unit, file="./fortsym_exact_quotients.f90", &
                    status="replace", action="write")
                write (unit, '(a)') code
                write (unit, '(a)') "program drive_exact_quotients"
                write (unit, '(a)') &
                    "use, intrinsic :: iso_fortran_env, only: real32, real64"
                write (unit, '(a)') "implicit none"
                write (unit, '(a)') "real("//output_kind//") :: r(6)"
                write (unit, '(a)') "call exact_constant_quotients(0.5_"// &
                    input_kind//", r(1), r(2), r(3), r(4), r(5), r(6))"
                write (unit, '(a)') "if (maxval(abs(real(r,real64) - &"
                write (unit, '(a)') &
                    "[1.0_real64/3.0_real64, 1.0_real64, 0.5_real64, "// &
                    "1.0_real64/3.0_real64, -0.25_real64, &"
                write (unit, '(a)') &
                    "2.0_real64/3.0_real64])) > "//tolerance//") error stop 1"
                write (unit, '(a)') "end program drive_exact_quotients"
                close (unit)
                do flags = 1, 2
                    command = "gfortran "
                    if (flags == 2) command = command// &
                        "-O2 -fno-fast-math -ffp-contract=off "
                    command = command//"-o ./fortsym_exact_quotients "// &
                        "./fortsym_exact_quotients.f90 "// &
                        "> ./fortsym_exact_quotients.log 2>&1"
                    call execute_command_line(command, wait=.true., exitstat=stat)
                    call ok("constant quotient kernel compiles", stat == 0)
                    if (stat /= 0) cycle
                    call execute_command_line("./fortsym_exact_quotients "// &
                        ">> ./fortsym_exact_quotients.log 2>&1", &
                        wait=.true., exitstat=stat)
                    call ok("constant quotients match independent rational oracle", &
                        stat == 0)
                end do
            end do
        end do
    end subroutine test_exact_constant_quotients

    !> 3.0/5.0*x must use the binary64 number nearest 3/5, as 3.0_dp/5.0_dp
    !> does, and not 3.0*(1/5.0), which is one unit in the last place above.
    subroutine test_real_constant_quotients_round_once()
        type(arena_t), target :: a
        type(expr_t) :: x, roots(3)
        character(:), allocatable :: code
        integer :: unit, stat
        logical :: good

        call a%init()
        x = sym(a, "x")
        roots(1) = x*real_expr(a, 3.0_dp)/real_expr(a, 5.0_dp)
        roots(2) = real_expr(a, 0.5_dp)*real_expr(a, 3.0_dp)*x/real_expr(a, 5.0_dp)
        roots(3) = real_expr(a, 10.0_dp)/real_expr(a, 7.0_dp)*x
        code = chars(emit_kernel(roots, spec_for("real_quotients", X_ARGS, &
            [character(len=2) :: "r1", "r2", "r3"]), good))
        call ok("real constant quotient kernel emits", good)
        if (.not. good) return
        open (newunit=unit, file="./fortsym_real_quotients.f90", &
            status="replace", action="write")
        write (unit, '(a)') code
        write (unit, '(a)') "program drive_real_quotients"
        write (unit, '(a)') "use, intrinsic :: iso_fortran_env, only: dp => real64"
        write (unit, '(a)') "implicit none"
        write (unit, '(a)') "real(dp) :: x, r(3)"
        write (unit, '(a)') "integer :: k"
        write (unit, '(a)') "do k = 1, 200"
        write (unit, '(a)') "call random_number(x)"
        write (unit, '(a)') "x = 4*x - 2"
        write (unit, '(a)') "call real_quotients(x, r(1), r(2), r(3))"
        write (unit, '(a)') "if (any(r /= x*[3.0_dp/5.0_dp, 3.0_dp/10.0_dp, "// &
            "10.0_dp/7.0_dp])) error stop 1"
        write (unit, '(a)') "end do"
        write (unit, '(a)') "end program drive_real_quotients"
        close (unit)
        call execute_command_line("gfortran -O0 -ffp-contract=off "// &
            "-o ./fortsym_real_quotients ./fortsym_real_quotients.f90 "// &
            "> ./fortsym_real_quotients.log 2>&1", wait=.true., exitstat=stat)
        call ok("real constant quotient kernel compiles", stat == 0)
        if (stat /= 0) return
        call execute_command_line("./fortsym_real_quotients "// &
            ">> ./fortsym_real_quotients.log 2>&1", wait=.true., exitstat=stat)
        call ok("real constant quotients round once at random points", stat == 0)
    end subroutine test_real_constant_quotients_round_once


    subroutine ok(label, cond)
        character(*), intent(in) :: label
        logical,      intent(in) :: cond
        if (.not. cond) then
            nfail = nfail + 1
            print *, "FAIL ", label
        end if
    end subroutine ok

    function parsed(a, text) result(e)
        type(arena_t), target, intent(inout) :: a
        character(*),          intent(in)    :: text
        type(expr_t)                         :: e
        character(:), allocatable :: message
        logical :: good
        e = parse_expr(a, text, good, message)
        if (.not. good) then
            nfail = nfail + 1
            print *, "PARSE-FAIL ", text, " : ", message
        end if
    end function parsed

    function spec_for(name, args, outs) result(sp)
        character(*), intent(in) :: name, args(:), outs(:)
        type(kernel_spec_t)      :: sp
        integer :: k

        sp%name = str(name)
        sp%mode = KERNEL_SUBROUTINE
        sp%generator = str("gen_test")
        allocate (sp%args(size(args)), sp%outputs(size(outs)))
        do k = 1, size(args)
            sp%args(k) = str(args(k))
        end do
        do k = 1, size(outs)
            sp%outputs(k) = str(outs(k))
        end do
    end function spec_for

    function func_one(name, first) result(e)
        character(*), intent(in) :: name
        type(expr_t), intent(in) :: first
        type(expr_t) :: e, arguments(1)

        arguments(1) = first
        e = func(name, arguments)
    end function func_one

    function func_two(name, first, second) result(e)
        character(*), intent(in) :: name
        type(expr_t), intent(in) :: first, second
        type(expr_t) :: e, arguments(2)

        arguments(1) = first
        arguments(2) = second
        e = func(name, arguments)
    end function func_two

    subroutine test_cse_finds_sharing()
        type(arena_t), target :: a
        type(expr_t) :: shared, roots(1)
        type(cse_result_t) :: res

        call a%init()

        ! sin(x*y) appears three times. Hash-consing already stores it once, so
        ! CSE has only to notice the reference count.
        shared = parsed(a, "sin(x*y)")
        roots(1) = parsed(a, "sin(x*y) + sin(x*y)*sin(x*y)")

        res = cse_analyse(roots, "t")
        call ok("shared subexpression named", res%n >= 1)
        call ok("the shared node is the repeated one", &
            any(res%ids(1:res%n) == shared%id))
    end subroutine test_cse_finds_sharing

    subroutine test_cse_skips_atoms()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(cse_result_t) :: res
        integer :: k
        logical :: named_an_atom

        call a%init()
        ! x appears many times but naming it would cost a line and save nothing.
        roots(1) = parsed(a, "x + x*x + x*x*x")

        res = cse_analyse(roots, "t")

        named_an_atom = .false.
        do k = 1, res%n
            if (a%nargs_of(res%ids(k)) == 0) named_an_atom = .true.
        end do
        call ok("atoms are not given temporaries", .not. named_an_atom)
    end subroutine test_cse_skips_atoms

    subroutine test_cse_policies()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: full_code, thresholded_code, none_code
        character(:), allocatable :: message
        integer :: unit, ios, stat

        call a%init()
        roots(1) = parsed(a, "sin(x*y) + sin(x*y)*sin(x*y)")

        spec = spec_for("cse_full", XY_ARGS, R_OUT)
        full_code = chars(emit_kernel(roots, spec))
        call ok("full CSE remains the default", index(full_code, "real(dp) :: sin_x_y") > 0)

        spec%name = str("cse_thresholded")
        spec%cse_level = CSE_THRESHOLDED
        spec%remat_threshold = 3
        thresholded_code = chars(emit_kernel(roots, spec))
        call ok("thresholded CSE can rematerialise a cheap shared node", &
            index(thresholded_code, "real(dp) :: t") == 0)

        spec%name = str("cse_none")
        spec%cse_level = CSE_NONE
        spec%remat_threshold = 0
        none_code = chars(emit_kernel(roots, spec))
        call ok("CSE-none emits no temporaries", index(none_code, "real(dp) :: t") == 0)

        open (newunit=unit, file="./fortsym_cse_policies.f90", &
            status="replace", action="write", iostat=ios)
        call ok("CSE policy fixture opens", ios == 0)
        if (ios /= 0) return
        write (unit, "(a)") full_code
        write (unit, "(a)") thresholded_code
        write (unit, "(a)") none_code
        write (unit, "(a)") "program drive_cse_policies"
        write (unit, "(a)") "  use, intrinsic :: iso_fortran_env, only: real64"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  real(real64), parameter :: x = 0.37_real64, y = -0.81_real64"
        write (unit, "(a)") "  real(real64) :: full, thresholded, none, expected"
        write (unit, "(a)") "  expected = sin(x*y) + sin(x*y)*sin(x*y)"
        write (unit, "(a)") "  call cse_full(x, y, full)"
        write (unit, "(a)") "  call cse_thresholded(x, y, thresholded)"
        write (unit, "(a)") "  call cse_none(x, y, none)"
        write (unit, "(a)") "  if (max(abs(full-expected), abs(thresholded-expected), &"
        write (unit, "(a)") "      abs(none-expected)) > 1.0e-14_real64) error stop 1"
        write (unit, "(a)") "end program drive_cse_policies"
        close (unit)
        call execute_command_line( &
            "gfortran -o ./fortsym_cse_policies ./fortsym_cse_policies.f90 "// &
            "> ./fortsym_cse_policies.log 2>&1", wait=.true., exitstat=stat)
        call ok("CSE policy variants compile", stat == 0)
        if (stat == 0) then
            call execute_command_line("./fortsym_cse_policies", wait=.true., &
                exitstat=stat)
            call ok("CSE policy variants match independent oracle", stat == 0)
        end if
    end subroutine test_cse_policies

    subroutine test_codegen_is_construction_history_independent()
        type(arena_t), target :: a, b
        type(expr_t) :: ax, ay, bx, by, shared_a, shared_b
        type(expr_t) :: roots_a(1), roots_b(1)
        character(:), allocatable :: code_a, code_b

        call a%init()
        call b%init()
        ax = sym(a, "x")
        ay = sym(a, "y")
        by = sym(b, "y")
        bx = sym(b, "x")
        shared_a = sin(ax*ay)
        shared_b = sin(by*bx)
        roots_a(1) = shared_a**2 + exp(shared_a) + ax*ay + 1
        roots_b(1) = 1 + by*bx + exp(shared_b) + shared_b**2

        code_a = chars(emit_kernel(roots_a, &
            spec_for("stable_k", XY_ARGS, R_OUT)))
        code_b = chars(emit_kernel(roots_b, &
            spec_for("stable_k", XY_ARGS, R_OUT)))
        call ok("codegen is byte-identical across construction histories", &
            code_a == code_b)
    end subroutine test_codegen_is_construction_history_independent

    subroutine test_operation_count_uses_shared_dag()
        type(arena_t), target :: a
        type(expr_t) :: roots(2)
        type(operation_count_t) :: counts

        call a%init()
        ! x*y is shared by both roots and must be charged once. The independent
        ! expected work is one multiplication, one addition, and two function
        ! calls: sin(x*y) + exp(x*y).
        roots(1) = parsed(a, "sin(x*y)")
        roots(2) = parsed(a, "sin(x*y) + exp(x*y)")

        counts = count_operations(roots)
        call ok("operation count additions", counts%additions == 1)
        call ok("operation count multiplications", counts%multiplications == 1)
        call ok("operation count functions", counts%functions == 2)
        call ok("operation count total", counts%total == 4)
    end subroutine test_operation_count_uses_shared_dag

    subroutine test_operation_cost_record()
        type(arena_t), target :: a
        type(expr_t) :: roots(2)
        type(operation_cost_record_t) :: record
        type(str_t) :: json
        character(:), allocatable :: code

        call a%init()
        ! The product is shared by both outputs. The independent hand count is
        ! two additions, one multiplication, and two named function calls.
        roots(1) = parsed(a, "a*b + sin(a)")
        roots(2) = parsed(a, "a*b + exp(b)")

        record = operation_cost(roots)
        call ok("cost record totals share the product", &
            record%total%additions == 2 .and. &
            record%total%multiplications == 1 .and. &
            record%total%functions == 2)
        call ok("cost record keeps FLOPs separate from instructions", &
            record%total%flops == 3 .and. record%total%instructions == 4)
        call ok("cost record identifies one FMA candidate", &
            record%total%fma_candidates == 1)
        call ok("cost record attributes each root", &
            size(record%per_root) == 2 .and. &
            all(record%per_root%flops == 2) .and. &
            all(record%per_root%fma_candidates == 1))
        call ok("cost record sorts transcendental names", &
            size(record%transcendental_names) == 2 .and. &
            chars(record%transcendental_names(1)) == "exp" .and. &
            chars(record%transcendental_names(2)) == "sin" .and. &
            all(record%transcendental_counts == [1, 1]))

        json = emit_cost_record(roots)
        call ok("cost record has a machine-readable schema", &
            index(chars(json), '"schema":"fortsym.operation_cost.v1"') > 0)
        call ok("cost record emits named transcendental counts", &
            index(chars(json), '"transcendentals":{"exp":1,"sin":1}') > 0)

        code = chars(emit_kernel(roots, spec_for("cost_k", AB_ARGS, R12_OUT), &
            cost_record=json))
        call ok("kernel emission supplies the same cost record", &
            len(code) > 0 .and. index(chars(json), '"flops":3') > 0)
    end subroutine test_operation_cost_record

    !> A large rational is projected once to a real64 literal, so the generated
    !> arithmetic and its independently counted work both contain no division.
    subroutine test_projected_exact_operation_count()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(operation_count_t) :: counts
        character(:), allocatable :: code

        call a%init()
        roots(1) = parsed(a, &
            "18446744073709551617/18446744073709551616")
        counts = count_operations(roots)
        code = chars(emit_kernel(roots, &
            spec_for("exact_k", X_ARGS, R_OUT)))
        call ok("projected exact count has no division", &
            counts%divisions == 0 .and. counts%total == 0)
        ! (2**64 + 1)/2**64 rounds to 1 in binary64.
        call ok("projected exact code is one literal", &
            index(code, "r = 1"//new_line("a")) > 0)
    end subroutine test_projected_exact_operation_count

    subroutine test_unrepresentable_exact_is_refused()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        character(:), allocatable :: code
        character(:), allocatable :: message
        logical :: good

        call a%init()
        roots(1) = exact(a, "1"//repeat("0", 400))
        code = chars(emit_kernel(roots, &
            spec_for("too_large_k", X_ARGS, R_OUT), good, message=message))
        call ok("non-finite exact kernel reports refusal", .not. good)
        call ok("non-finite exact kernel emits no partial source", &
            len(code) == 0)
    end subroutine test_unrepresentable_exact_is_refused

    subroutine test_real_algebraic_codegen()
        type(arena_t), target :: a
        type(expr_t) :: roots(1), algebraic_root
        type(kernel_spec_t) :: spec
        type(str_t) :: two_text, root_text, complex_text
        character(:), allocatable :: code, message
        logical :: bridge_ok, good
        integer :: unit, ios, stat

        call a%init()
        two_text = algebraic_from_re_im("2", "0", bridge_ok)
        root_text = algebraic_sqrt(chars(two_text), bridge_ok)
        algebraic_root = algebraic_expr(a, chars(root_text), bridge_ok)
        roots(1) = sym(a, "x") + algebraic_root
        spec = spec_for("real_algebraic_k", X_ARGS, R_OUT)
        code = chars(emit_kernel(roots, spec, good, message=message))
        call ok("real algebraic kernel is accepted", good)
        call ok("real algebraic kernel has source", good .and. len(code) > 0)
        if (.not. good) return

        open (newunit=unit, file="./fortsym_real_algebraic.f90", &
            status="replace", action="write", iostat=ios)
        call ok("real algebraic fixture opens", ios == 0)
        if (ios /= 0) return
        write (unit, "(a)") code
        write (unit, "(a)") "program drive_real_algebraic"
        write (unit, "(a)") "  use, intrinsic :: iso_fortran_env, only: real64"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  real(real64) :: value"
        write (unit, "(a)") "  call real_algebraic_k(3.0_real64, value)"
        write (unit, "(a)") "  if (abs(value - 4.4142135623730951_real64) > 0.0_real64) error stop 1"
        write (unit, "(a)") "end program drive_real_algebraic"
        close (unit)
        call execute_command_line( &
            "gfortran -o ./fortsym_real_algebraic "// &
            "./fortsym_real_algebraic.f90 > ./fortsym_real_algebraic.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("real algebraic kernel compiles", stat == 0)
        if (stat /= 0) return
        call execute_command_line("./fortsym_real_algebraic", wait=.true., &
            exitstat=stat)
        call ok("real algebraic kernel matches independent sqrt(2) oracle", &
            stat == 0)

        complex_text = algebraic_from_re_im("1/2", "3/4", bridge_ok)
        roots(1) = algebraic_expr(a, chars(complex_text), bridge_ok)
        code = chars(emit_kernel(roots, spec, good, message=message))
        call ok("non-real algebraic kernel remains refused", &
            .not. good .and. len(code) == 0)
    end subroutine test_real_algebraic_codegen

    subroutine test_temporaries_are_declared()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        character(:), allocatable :: code

        call a%init()
        roots(1) = parsed(a, "sin(x*y) + sin(x*y)*sin(x*y)")
        code = chars(emit_kernel(roots, spec_for("k", XY_ARGS, R_OUT)))

        ! Every temporary must be declared. KiLCA's generated kernels used
        ! implicit real(dp) (s-t) instead, which types anything beginning with s
        ! or t and turns a misspelling into a silent zero.
        call ok("declares temporaries", index(code, "real(dp) :: sin_x_y") > 0)
        call ok("no implicit typing", index(code, "implicit real") == 0)
        call ok("has implicit none", index(code, "implicit none") > 0)
        call ok("declares inputs", index(code, "intent(in) :: x, y") > 0)
        call ok("declares output", index(code, "intent(out) :: r") > 0)
        call ok("names its generator", index(code, "gen_test") > 0)
    end subroutine test_temporaries_are_declared

    subroutine test_precision_modes()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code
        integer :: unit, ios, stat

        call a%init()
        roots(1) = parsed(a, "x*y + sin(x) + 1.25")
        spec = spec_for("precision_leaf", XY_ARGS, R_OUT)
        spec%module_name = str("generated_precision")

        spec%precision = PRECISION_REAL32
        code = chars(emit_kernel(roots, spec))
        call ok("real32 uses an explicit kind", &
            index(code, "real(real32), intent(in) :: x, y") > 0 .and. &
            index(code, "real(real32), intent(out) :: r") > 0 .and. &
            index(code, "_real32") > 0)
        call ok("real32 does not use the double kind", &
            index(code, "real(dp)") == 0)

        open (newunit=unit, file="./fortsym_gen_real32.f90", &
            status="replace", action="write", iostat=ios)
        call ok("real32 fixture opens", ios == 0)
        if (ios /= 0) return
        write (unit, "(a)") code
        write (unit, "(a)") "program drive_real32"
        write (unit, "(a)") "  use generated_precision, only: precision_leaf"
        write (unit, "(a)") "  use, intrinsic :: iso_fortran_env, only: real32"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  real(real32) :: x, y, r"
        write (unit, "(a)") "  x = 0.37_real32; y = -0.81_real32"
        write (unit, "(a)") "  call precision_leaf(x, y, r)"
        write (unit, "(a)") "  if (abs(r - (x*y + sin(x) + 1.25_real32)) > 2.0e-6_real32) error stop 1"
        write (unit, "(a)") "end program drive_real32"
        close (unit)
        call execute_command_line( &
            "gfortran -J . -o ./fortsym_gen_real32 "// &
            "./fortsym_gen_real32.f90 > ./fortsym_gen_real32.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("real32 generated kernel compiles", stat == 0)
        if (stat == 0) then
            call execute_command_line("./fortsym_gen_real32", wait=.true., &
                exitstat=stat)
            call ok("real32 generated kernel runs", stat == 0)
        end if

        spec%precision = PRECISION_MIXED
        code = chars(emit_kernel(roots, spec))
        call ok("mixed precision exposes both kinds", &
            index(code, "real(real32), intent(in) :: x, y") > 0 .and. &
            index(code, "real(real64), intent(out) :: r") > 0 .and. &
            index(code, "_real32") > 0)

        open (newunit=unit, file="./fortsym_gen_mixed.f90", &
            status="replace", action="write", iostat=ios)
        call ok("mixed fixture opens", ios == 0)
        if (ios /= 0) return
        write (unit, "(a)") code
        write (unit, "(a)") "program drive_mixed"
        write (unit, "(a)") "  use generated_precision, only: precision_leaf"
        write (unit, "(a)") "  use, intrinsic :: iso_fortran_env, only: real32, real64"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  real(real32) :: x, y"
        write (unit, "(a)") "  real(real64) :: r"
        write (unit, "(a)") "  x = 0.37_real32; y = -0.81_real32"
        write (unit, "(a)") "  call precision_leaf(x, y, r)"
        write (unit, "(a)") "  if (abs(r - real(x*y + sin(x) + 1.25_real32, real64)) > 2.0e-6_real64) error stop 1"
        write (unit, "(a)") "end program drive_mixed"
        close (unit)
        call execute_command_line( &
            "gfortran -J . -o ./fortsym_gen_mixed "// &
            "./fortsym_gen_mixed.f90 > ./fortsym_gen_mixed.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("mixed generated kernel compiles", stat == 0)
        if (stat == 0) then
            call execute_command_line("./fortsym_gen_mixed", wait=.true., &
                exitstat=stat)
            call ok("mixed generated kernel runs", stat == 0)
        end if
    end subroutine test_precision_modes

    subroutine test_default_temporary_prefix()
        type(arena_t), target :: a
        type(expr_t) :: x, y, shared, roots(1)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code

        call a%init()
        x = sym(a, "x")
        y = sym(a, "y")
        shared = exp(x*y)
        roots(1) = shared + shared*shared
        spec = spec_for("k", XY_ARGS, R_OUT)
        spec%temp_prefix = str("")
        code = chars(emit_kernel(roots, spec))

        call ok("empty temporary prefix names the temporary after its value", &
            index(code, "real(dp) :: exp_x_y") > 0)
    end subroutine test_default_temporary_prefix

    subroutine test_simplified_negative_product_emission()
        type(arena_t), target :: a
        type(symengine_engine_t) :: engine
        type(engine_result_t) :: simplified
        type(expr_t) :: x, values(1), variables(1), cotangents(1), roots(1)
        character(:), allocatable :: code

        call a%init()
        engine = make_symengine_engine(a)
        x = sym(a, "x")
        values(1) = erfc(x)
        variables(1) = x
        cotangents(1) = sym(a, "u")
        roots = vjp(values, variables, cotangents)
        simplified = engine%simplify(roots(1))
        call ok("erfc VJP simplification succeeds", simplified%ok)
        if (.not. simplified%ok) return
        roots(1) = simplified%value
        code = chars(emit_kernel(roots, spec_for("k", XU_ARGS, VJP_OUT)))
        call ok("negative product has no doubled unary sign", &
            index(code, "--") == 0)
        call ok("negative product has no embedded negative factor", &
            index(code, "*-") == 0)
    end subroutine test_simplified_negative_product_emission

    subroutine test_explicit_regeneration_command()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code

        call a%init()
        roots(1) = parsed(a, "x*x")
        spec = spec_for("k", X_ARGS, R_OUT)
        spec%regenerate_command = str("fpm run --example gen_k")
        code = chars(emit_kernel(roots, spec))
        call ok("explicit regeneration command", &
            index(code, "Regenerate with: fpm run --example gen_k") > 0)
    end subroutine test_explicit_regeneration_command

    subroutine test_generator_revision()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code

        call a%init()
        roots(1) = parsed(a, "x*x")
        spec = spec_for("k", X_ARGS, R_OUT)
        spec%generator_revision = str("fortsym@0123456789abcdef")
        code = chars(emit_kernel(roots, spec))
        call ok("generator revision", &
            index(code, "Generator revision: fortsym@0123456789abcdef") > 0)
    end subroutine test_generator_revision

    subroutine test_module_wrapper()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code
        integer :: unit, ios, stat

        call a%init()
        roots(1) = parsed(a, "x*x")
        spec = spec_for("k", X_ARGS, R_OUT)
        spec%module_name = str("generated_k")
        code = chars(emit_kernel(roots, spec))
        call ok("module wrapper declaration", &
            index(code, "module generated_k") > 0)
        call ok("module wrapper exports kernel", &
            index(code, "public :: k") > 0)
        call ok("module wrapper contains procedures", &
            index(code, "contains") > 0)
        call ok("module wrapper closes", &
            index(code, "end module generated_k") > 0)

        open (newunit=unit, file="./fortsym_gen_module.f90", &
            status="replace", action="write", iostat=ios)
        if (ios /= 0) then
            call ok("module wrapper fixture opens", .false.)
            return
        end if
        write (unit, "(a)") code
        write (unit, "(a)") "program drive_module"
        write (unit, "(a)") "  use generated_k, only: k"
        write (unit, "(a)") "  use, intrinsic :: iso_fortran_env, only: dp => real64"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  real(dp) :: r"
        write (unit, "(a)") "  call k(3.0_dp, r)"
        write (unit, "(a)") "  if (abs(r - 9.0_dp) > 1.0e-14_dp) error stop 1"
        write (unit, "(a)") "end program drive_module"
        close (unit)
        call execute_command_line( &
            "gfortran -J . -o ./fortsym_gen_module "// &
            "./fortsym_gen_module.f90 > ./fortsym_gen_module.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("module-wrapped kernel compiles", stat == 0)
        if (stat == 0) then
            call execute_command_line("./fortsym_gen_module", wait=.true., &
                exitstat=stat)
            call ok("module-wrapped kernel runs", stat == 0)
        end if
    end subroutine test_module_wrapper

    !> Two kernels of a module whose header holds the import and `implicit none`.
    subroutine test_module_member()
        type(arena_t), target :: a
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code
        integer :: unit, stat

        call a%init()
        spec = spec_for("square", X_ARGS, R_OUT)
        spec%module_member = .true.
        code = chars(emit_kernel([parsed(a, "x*x/2")], spec))
        spec%name = str("cube")
        code = code//chars(emit_kernel([parsed(a, "x^3")], spec))
        call ok("module members repeat no header", index(code, "implicit none") == 0 &
            .and. index(code, "iso_fortran_env") == 0 .and. index(code, "Generat") == 0)
        open (newunit=unit, file="./fortsym_gen_member.f90", status="replace", action="write")
        write (unit, "(a)") "module members", &
            "  use, intrinsic :: iso_fortran_env, only: dp => real64", &
            "  implicit none", "  private :: dp", "contains", code, "end module members", &
            "program drive_members", "  use members", "  implicit none", &
            "  double precision :: r", "  call square(3d0, r)", &
            "  if (abs(r - 4.5d0) > 1d-14) error stop 1", "  call cube(2d0, r)", &
            "  if (abs(r - 8d0) > 1d-14) error stop 2", "end program drive_members"
        close (unit)
        call execute_command_line("gfortran -J . -o ./fortsym_gen_member "// &
            "./fortsym_gen_member.f90 > ./fortsym_gen_member.log 2>&1 && "// &
            "./fortsym_gen_member", exitstat=stat)
        call ok("module members compile and evaluate", stat == 0)
    end subroutine test_module_member

    subroutine test_intrinsic_integer_argument_is_real()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code
        integer :: unit, ios, stat

        call a%init()
        roots(1) = func_two("max", num(a, 0), sym(a, "x"))
        spec = spec_for("clamp_zero", X_ARGS, R_OUT)
        spec%module_name = str("generated_clamp_zero")
        code = chars(emit_kernel(roots, spec))

        open (newunit=unit, file="./fortsym_gen_intrinsic.f90", &
            status="replace", action="write", iostat=ios)
        if (ios /= 0) then
            call ok("intrinsic fixture opens", .false.)
            return
        end if
        write (unit, "(a)") code
        write (unit, "(a)") "program drive_intrinsic"
        write (unit, "(a)") "  use generated_clamp_zero, only: clamp_zero"
        write (unit, "(a)") "  use, intrinsic :: iso_fortran_env, only: dp => real64"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  real(dp) :: r"
        write (unit, "(a)") "  call clamp_zero(-2.0_dp, r)"
        write (unit, "(a)") "  if (r /= 0.0_dp) error stop 1"
        write (unit, "(a)") "  call clamp_zero(3.0_dp, r)"
        write (unit, "(a)") "  if (r /= 3.0_dp) error stop 2"
        write (unit, "(a)") "end program drive_intrinsic"
        close (unit)
        call execute_command_line( &
            "gfortran -J . -o ./fortsym_gen_intrinsic "// &
            "./fortsym_gen_intrinsic.f90 "// &
            "> ./fortsym_gen_intrinsic.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("real intrinsic literal kernel compiles", stat == 0)
        if (stat == 0) then
            call execute_command_line("./fortsym_gen_intrinsic", &
                wait=.true., exitstat=stat)
            call ok("real intrinsic literal kernel runs", stat == 0)
        end if
    end subroutine test_intrinsic_integer_argument_is_real

    !> Indexing a declared array is emitted through the same path as a call, so
    !> the real-literal rule for intrinsic arguments must not reach it. The
    !> oracle is the Fortran standard, not the current printer: a subscript has
    !> to be an integer, so x(1.0_dp) does not compile at all.
    subroutine test_array_subscript_stays_integer()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code
        integer :: unit, ios, stat

        call a%init()
        ! exp(x(1)) mixes both rules in one expression: exp takes a real
        ! argument, while the subscript inside it must stay an integer.
        roots(1) = func_one("exp", func_one("x", num(a, 1)))
        spec = spec_for("index_first", X_ARGS, R_OUT)
        spec%module_name = str("generated_index_first")
        allocate (spec%arg_shapes(1))
        spec%arg_shapes(1) = str("(2)")
        code = chars(emit_kernel(roots, spec))

        call ok("subscript is not emitted as a real literal", &
            index(code, "x(1.0") == 0)
        call ok("subscript is emitted as an integer", index(code, "x(1)") > 0)

        open (newunit=unit, file="./fortsym_gen_subscript.f90", &
            status="replace", action="write", iostat=ios)
        if (ios /= 0) then
            call ok("subscript fixture opens", .false.)
            return
        end if
        write (unit, "(a)") code
        write (unit, "(a)") "program drive_subscript"
        write (unit, "(a)") "  use generated_index_first, only: index_first"
        write (unit, "(a)") "  use, intrinsic :: iso_fortran_env, only: dp => real64"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  real(dp) :: r"
        write (unit, "(a)") "  call index_first([0.0_dp, 9.0_dp], r)"
        write (unit, "(a)") "  if (abs(r - 1.0_dp) > 1.0e-12_dp) error stop 1"
        write (unit, "(a)") "end program drive_subscript"
        close (unit)
        call execute_command_line( &
            "gfortran -J . -o ./fortsym_gen_subscript "// &
            "./fortsym_gen_subscript.f90 "// &
            "> ./fortsym_gen_subscript.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("indexed kernel compiles", stat == 0)
        if (stat == 0) then
            call execute_command_line("./fortsym_gen_subscript", &
                wait=.true., exitstat=stat)
            call ok("indexed kernel runs", stat == 0)
        end if
    end subroutine test_array_subscript_stays_integer

    subroutine test_complex_kernel()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code
        integer :: unit, ios, stat

        call a%init()
        roots(1) = parsed(a, "y/x")
        spec = spec_for("complex_quotient", XY_ARGS, VALUE_OUT)
        spec%module_name = str("generated_complex_quotient")
        spec%scalar_type = str("complex(dp)")
        code = chars(emit_kernel(roots, spec))
        call ok("complex inputs are declared", &
            index(code, "complex(dp), intent(in) :: x, y") > 0)
        call ok("complex outputs are declared", &
            index(code, "complex(dp), intent(out) :: value") > 0)

        open (newunit=unit, file="./fortsym_gen_complex.f90", &
            status="replace", action="write", iostat=ios)
        if (ios /= 0) then
            call ok("complex kernel fixture opens", .false.)
            return
        end if
        write (unit, "(a)") code
        write (unit, "(a)") "program drive_complex"
        write (unit, "(a)") "  use generated_complex_quotient"
        write (unit, "(a)") "  use, intrinsic :: iso_fortran_env, only: dp => real64"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  complex(dp) :: value"
        write (unit, "(a)") "  call complex_quotient((1.0_dp, 2.0_dp), "// &
            "(3.0_dp, -1.0_dp), value)"
        write (unit, "(a)") "  if (abs(value - (0.2_dp, -1.4_dp)) > "// &
            "1.0e-14_dp) error stop 1"
        write (unit, "(a)") "end program drive_complex"
        close (unit)
        call execute_command_line( &
            "gfortran -J . -o ./fortsym_gen_complex "// &
            "./fortsym_gen_complex.f90 > ./fortsym_gen_complex.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("complex generated kernel compiles", stat == 0)
        if (stat == 0) then
            call execute_command_line("./fortsym_gen_complex", wait=.true., &
                exitstat=stat)
            call ok("complex generated kernel runs", stat == 0)
        end if
    end subroutine test_complex_kernel

    subroutine test_mixed_real_complex_kernel()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code
        integer :: unit, ios, stat

        call a%init()
        roots(1) = parsed(a, "z/r")
        spec = spec_for("mixed_quotient", ZR_ARGS, VALUE_OUT)
        spec%module_name = str("generated_mixed_quotient")
        spec%scalar_type = str("complex(dp)")
        allocate (spec%arg_types(2))
        spec%arg_types(1) = str("complex(dp)")
        spec%arg_types(2) = str("real(dp)")
        code = chars(emit_kernel(roots, spec))
        call ok("mixed complex input is declared", &
            index(code, "complex(dp), intent(in) :: z") > 0)
        call ok("mixed real input is declared", &
            index(code, "real(dp), intent(in) :: r") > 0)

        open (newunit=unit, file="./fortsym_gen_mixed.f90", &
            status="replace", action="write", iostat=ios)
        if (ios /= 0) then
            call ok("mixed kernel fixture opens", .false.)
            return
        end if
        write (unit, "(a)") code
        write (unit, "(a)") "program drive_mixed"
        write (unit, "(a)") "  use generated_mixed_quotient"
        write (unit, "(a)") "  use, intrinsic :: iso_fortran_env, only: dp => real64"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  complex(dp) :: value"
        write (unit, "(a)") "  call mixed_quotient((3.0_dp, -1.0_dp), 2.0_dp, value)"
        write (unit, "(a)") "  if (value /= (1.5_dp, -0.5_dp)) error stop 1"
        write (unit, "(a)") "end program drive_mixed"
        close (unit)
        call execute_command_line( &
            "gfortran -J . -o ./fortsym_gen_mixed "// &
            "./fortsym_gen_mixed.f90 > ./fortsym_gen_mixed.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("mixed generated kernel compiles", stat == 0)
        if (stat == 0) then
            call execute_command_line("./fortsym_gen_mixed", wait=.true., &
                exitstat=stat)
            call ok("mixed kernel preserves intrinsic quotient", stat == 0)
        end if
    end subroutine test_mixed_real_complex_kernel

    subroutine test_array_shaped_arguments()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code
        integer :: unit, ios, stat

        call a%init()
        roots(1) = sym(a, "x(1)")*sym(a, "v(1)")
        spec = spec_for("array_product", XV_ARGS, JVP_OUT)
        spec%module_name = str("generated_array_product")
        allocate (spec%arg_shapes(2), spec%output_shapes(1), &
            spec%output_references(1))
        spec%arg_shapes(1) = str("(1)")
        spec%arg_shapes(2) = str("(1)")
        spec%output_shapes(1) = str("(1)")
        spec%output_references(1) = str("jvp(1)")
        code = chars(emit_kernel(roots, spec))
        call ok("array input declarations", &
            index(code, "intent(in) :: x(1), v(1)") > 0)
        call ok("array output declaration", &
            index(code, "intent(out) :: jvp(1)") > 0)
        call ok("array output reference", &
            index(code, "jvp(1) = v(1)*x(1)") > 0)

        open (newunit=unit, file="./fortsym_gen_array.f90", &
            status="replace", action="write", iostat=ios)
        if (ios /= 0) then
            call ok("array kernel fixture opens", .false.)
            return
        end if
        write (unit, "(a)") code
        write (unit, "(a)") "program drive_array"
        write (unit, "(a)") "  use generated_array_product, only: array_product"
        write (unit, "(a)") "  use, intrinsic :: iso_fortran_env, only: dp => real64"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  real(dp) :: x(1), v(1), jvp(1)"
        write (unit, "(a)") "  x = 3.0_dp; v = 2.0_dp"
        write (unit, "(a)") "  call array_product(x, v, jvp)"
        write (unit, "(a)") "  if (abs(jvp(1) - 6.0_dp) > 1.0e-14_dp) error stop 1"
        write (unit, "(a)") "end program drive_array"
        close (unit)
        call execute_command_line( &
            "gfortran -J . -o ./fortsym_gen_array "// &
            "./fortsym_gen_array.f90 > ./fortsym_gen_array.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("array-shaped generated kernel compiles", stat == 0)
        if (stat == 0) then
            call execute_command_line("./fortsym_gen_array", wait=.true., &
                exitstat=stat)
            call ok("array-shaped generated kernel runs", stat == 0)
        end if
    end subroutine test_array_shaped_arguments

    subroutine test_rank_two_array_arguments()
        type(arena_t), target :: a
        type(expr_t) :: roots(4)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code
        integer :: unit, ios, stat

        call a%init()
        roots(1) = sym(a, "x(1,1)")*sym(a, "v(1,1)")
        roots(2) = sym(a, "x(2,1)")*sym(a, "v(2,1)")
        roots(3) = sym(a, "x(1,2)")*sym(a, "v(1,2)")
        roots(4) = sym(a, "x(2,2)")*sym(a, "v(2,2)")
        spec = spec_for("matrix_product", XV_ARGS, JVP_OUT)
        spec%module_name = str("generated_matrix_product")
        allocate (spec%arg_shapes(2), spec%output_shapes(1), &
            spec%output_references(4))
        spec%arg_shapes(1) = str("(2,2)")
        spec%arg_shapes(2) = str("(2,2)")
        spec%output_shapes(1) = str("(2,2)")
        spec%output_references(1) = str("jvp(1,1)")
        spec%output_references(2) = str("jvp(2,1)")
        spec%output_references(3) = str("jvp(1,2)")
        spec%output_references(4) = str("jvp(2,2)")
        code = chars(emit_kernel(roots, spec))
        call ok("rank-two input declarations", &
            index(code, "intent(in) :: x(2,2), v(2,2)") > 0)
        call ok("rank-two output declaration", &
            index(code, "intent(out) :: jvp(2,2)") > 0)

        open (newunit=unit, file="./fortsym_gen_matrix.f90", &
            status="replace", action="write", iostat=ios)
        if (ios /= 0) then
            call ok("rank-two kernel fixture opens", .false.)
            return
        end if
        write (unit, "(a)") code
        write (unit, "(a)") "program drive_matrix"
        write (unit, "(a)") "  use generated_matrix_product"
        write (unit, "(a)") "  use, intrinsic :: iso_fortran_env, only: dp => real64"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  real(dp) :: x(2,2), v(2,2), jvp(2,2)"
        write (unit, "(a)") "  x = reshape([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp], [2,2])"
        write (unit, "(a)") "  v = reshape([5.0_dp, 6.0_dp, 7.0_dp, 8.0_dp], [2,2])"
        write (unit, "(a)") "  call matrix_product(x, v, jvp)"
        write (unit, "(a)") "  if (any(abs(jvp - x*v) > 1.0e-14_dp)) error stop 1"
        write (unit, "(a)") "end program drive_matrix"
        close (unit)
        call execute_command_line( &
            "gfortran -J . -o ./fortsym_gen_matrix "// &
            "./fortsym_gen_matrix.f90 > ./fortsym_gen_matrix.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("rank-two generated kernel compiles", stat == 0)
        if (stat == 0) then
            call execute_command_line("./fortsym_gen_matrix", wait=.true., &
                exitstat=stat)
            call ok("rank-two generated kernel runs", stat == 0)
        end if
    end subroutine test_rank_two_array_arguments

    subroutine test_multi_element_array_output()
        type(arena_t), target :: a
        type(expr_t) :: roots(2)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code
        integer :: unit, ios, stat

        call a%init()
        roots(1) = sym(a, "x") + 1
        roots(2) = sym(a, "x")*2
        spec = spec_for("array_fill", X_ARGS, Y_OUT)
        spec%module_name = str("generated_array_fill")
        allocate (spec%output_shapes(1), spec%output_references(2))
        spec%output_shapes(1) = str("(2)")
        spec%output_references(1) = str("y(1)")
        spec%output_references(2) = str("y(2)")
        code = chars(emit_kernel(roots, spec))
        call ok("multi-element array declared once", &
            index(code, "intent(out) :: y(2)") > 0)
        call ok("first array element assigned", &
            index(code, "y(1) = x + 1") > 0)
        call ok("second array element assigned", &
            index(code, "y(2) = x*2") > 0)

        open (newunit=unit, file="./fortsym_gen_array_fill.f90", &
            status="replace", action="write", iostat=ios)
        if (ios /= 0) then
            call ok("multi-element array fixture opens", .false.)
            return
        end if
        write (unit, "(a)") code
        write (unit, "(a)") "program drive_array_fill"
        write (unit, "(a)") "  use generated_array_fill, only: array_fill"
        write (unit, "(a)") "  use, intrinsic :: iso_fortran_env, only: dp => real64"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  real(dp) :: y(2)"
        write (unit, "(a)") "  call array_fill(3.0_dp, y)"
        write (unit, "(a)") "  if (maxval(abs(y - [4.0_dp, 6.0_dp])) > 1.0e-14_dp) error stop 1"
        write (unit, "(a)") "end program drive_array_fill"
        close (unit)
        call execute_command_line( &
            "gfortran -J . -o ./fortsym_gen_array_fill "// &
            "./fortsym_gen_array_fill.f90 "// &
            "> ./fortsym_gen_array_fill.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("multi-element array kernel compiles", stat == 0)
        if (stat == 0) then
            call execute_command_line( &
                "./fortsym_gen_array_fill", wait=.true., exitstat=stat)
            call ok("multi-element array kernel runs", stat == 0)
        end if
    end subroutine test_multi_element_array_output

    subroutine test_pure_elemental_procedure()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code
        integer :: unit, ios, stat

        call a%init()
        roots(1) = sym(a, "x")*sym(a, "v")
        spec = spec_for("elemental_product", XV_ARGS, JVP_OUT)
        spec%module_name = str("generated_elemental_product")
        spec%pure_procedure = .true.
        spec%elemental_procedure = .true.
        code = chars(emit_kernel(roots, spec))
        call ok("pure elemental declaration", &
            index(code, "pure elemental subroutine elemental_product") > 0)

        open (newunit=unit, file="./fortsym_gen_elemental.f90", &
            status="replace", action="write", iostat=ios)
        if (ios /= 0) then
            call ok("elemental kernel fixture opens", .false.)
            return
        end if
        write (unit, "(a)") code
        write (unit, "(a)") "program drive_elemental"
        write (unit, "(a)") "  use generated_elemental_product"
        write (unit, "(a)") "  use, intrinsic :: iso_fortran_env, only: dp => real64"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  real(dp) :: x(2), v(2), jvp(2)"
        write (unit, "(a)") "  x = [3.0_dp, 4.0_dp]; v = [2.0_dp, -1.0_dp]"
        write (unit, "(a)") "  call elemental_product(x, v, jvp)"
        write (unit, "(a)") "  if (any(abs(jvp - [6.0_dp, -4.0_dp]) > 1.0e-14_dp)) error stop 1"
        write (unit, "(a)") "end program drive_elemental"
        close (unit)
        call execute_command_line( &
            "gfortran -J . -o ./fortsym_gen_elemental "// &
            "./fortsym_gen_elemental.f90 "// &
            "> ./fortsym_gen_elemental.log 2>&1", wait=.true., &
            exitstat=stat)
        call ok("pure elemental generated kernel compiles", stat == 0)
        if (stat == 0) then
            call execute_command_line("./fortsym_gen_elemental", &
                wait=.true., exitstat=stat)
            call ok("pure elemental generated kernel maps arrays", stat == 0)
        end if
    end subroutine test_pure_elemental_procedure

    subroutine test_device_leaf_annotations()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code, cpu_code, openmp_code, openacc_code
        character(:), allocatable :: combined_code
        integer :: unit, ios, stat, command_status

        call a%init()
        roots(1) = parsed(a, "x*x")
        spec = spec_for("k", X_ARGS, R_OUT)
        spec%module_name = str("generated_device_leaf")
        spec%pure_procedure = .true.
        spec%openmp_declare_target = .true.
        spec%openacc_routine_seq = .true.
        spec%nvfortran_inline = .true.
        code = chars(emit_kernel(roots, spec))
        call ok("OpenACC routine directive", &
            index(code, "!$acc routine seq") > 0)
        call ok("NVFORTRAN inline pragma immediately precedes procedure", &
            index(code, "!NVF$ INLINE"//new_line("a")// &
            "    pure subroutine k(x, r)") > 0)
        call ok("OpenMP declare-target directive annotates the leaf", &
            index(code, "!$omp declare target") > 0)
        call ok("device emission adds no parallel schedule", &
            index(code, "!$omp target") == 0 .and. &
            index(code, "!$acc parallel") == 0 .and. &
            index(code, "!$acc kernels") == 0)

        spec%target = TARGET_FORTRAN_CPU
        cpu_code = chars(emit_kernel(roots, spec))
        call ok("explicit CPU target suppresses legacy directives", &
            index(cpu_code, "!$omp") == 0 .and. index(cpu_code, "!$acc") == 0)

        spec%target = TARGET_FORTRAN_OPENMP_TARGET
        openmp_code = chars(emit_kernel(roots, spec))
        call ok("explicit OpenMP target selects only OpenMP", &
            index(openmp_code, "!$omp declare target") > 0 .and. &
            index(openmp_code, "!$acc") == 0)

        spec%target = TARGET_FORTRAN_OPENACC
        openacc_code = chars(emit_kernel(roots, spec))
        call ok("explicit OpenACC target selects only OpenACC", &
            index(openacc_code, "!$acc routine seq") > 0 .and. &
            index(openacc_code, "!$omp") == 0)

        spec%target = TARGET_FORTRAN_OPENMP_TARGET_AND_OPENACC
        combined_code = chars(emit_kernel(roots, spec))
        call ok("explicit combined target preserves legacy bytes", &
            combined_code == code)

        call ok("legacy dual-target output remains unchanged", &
            index(code, "!$omp declare target") > 0 .and. &
            index(code, "!$acc routine seq") > 0)

        open (newunit=unit, file="./fortsym_gen_device_leaf.f90", &
            status="replace", action="write", iostat=ios)
        if (ios /= 0) then
            call ok("device leaf fixture opens", .false.)
            return
        end if
        write (unit, "(a)") code
        close (unit)
        call execute_command_line( &
            "gfortran -fopenmp -c -J /tmp -o ./fortsym_gen_device_leaf.o "// &
            "./fortsym_gen_device_leaf.f90 "// &
            "> ./fortsym_gen_device_leaf.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("OpenMP-annotated generated leaf compiles", stat == 0)
        open (newunit=unit, file="./fortsym_gen_device_driver.f90", &
            status="replace", action="write")
        write (unit, "(a)") "program device_oracle"
        write (unit, "(a)") "use generated_device_leaf, only: k"
        write (unit, "(a)") "use, intrinsic :: iso_fortran_env, only: real64"
        write (unit, "(a)") "implicit none"
        write (unit, "(a)") "real(real64) :: x, r"
        write (unit, "(a)") "integer :: i"
        write (unit, "(a)") "do i = -16, 16"
        write (unit, "(a)") "x = real(i, real64)/4.0_real64"
        write (unit, "(a)") "call k(x, r)"
        write (unit, "(a)") "if (r /= x*x) error stop 'device leaf value differs'"
        write (unit, "(a)") "end do"
        write (unit, "(a)") "end program device_oracle"
        close (unit)
        call execute_command_line( &
            "gfortran -fopenmp -fopenacc -foffload=disable -J /tmp -I /tmp "// &
            "./fortsym_gen_device_leaf.f90 ./fortsym_gen_device_driver.f90 "// &
            "-o ./fortsym_gen_device_driver > ./fortsym_gen_device_driver.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("dual-annotated leaf compiles with OpenMP and OpenACC", stat == 0)
        if (stat == 0) then
            call execute_command_line("./fortsym_gen_device_driver", &
                wait=.true., exitstat=stat)
            call ok("dual-annotated leaf matches independent square oracle", stat == 0)
        end if
        stat = 1
        call execute_command_line("command -v ifx > /dev/null 2>&1", &
            wait=.true., exitstat=stat, cmdstat=command_status)
        if (command_status == 0 .and. stat == 0) then
            call execute_command_line( &
                "ifx -fiopenmp -module /tmp -I /tmp "// &
                "./fortsym_gen_device_leaf.f90 ./fortsym_gen_device_driver.f90 "// &
                "-o ./fortsym_gen_device_ifx > ./fortsym_gen_device_ifx.log 2>&1", &
                wait=.true., exitstat=stat)
            call ok("IFX accepts dual-annotated leaf specification", stat == 0)
            if (stat == 0) then
                call execute_command_line("./fortsym_gen_device_ifx", &
                    wait=.true., exitstat=stat)
                call ok("IFX device leaf matches independent square oracle", stat == 0)
            end if
        end if
    end subroutine test_device_leaf_annotations

    subroutine test_product_codegen_scales_linearly()
        integer :: operations8, operations16

        operations8 = product_operations(8, "a")
        operations16 = product_operations(16, "b")
        call ok("contracted product code grows near-linearly", &
            2*operations16 <= 5*operations8)
    end subroutine test_product_codegen_scales_linearly

    function product_operations(n, prefix) result(total)
        integer, intent(in) :: n
        character(*), intent(in) :: prefix
        integer :: total
        type(arena_t), target :: a
        type(expr_t), allocatable :: x(:), direction(:), variables(:)
        type(expr_t), allocatable :: tangents(:), cotangent(:), products(:)
        type(expr_t) :: forward(1)
        type(expr_t) :: value_root(1)
        type(expr_t), allocatable :: roots(:)
        type(expr_t) :: value, sum_x
        type(operation_count_t) :: operations
        character(3) :: index_text
        integer :: i

        call a%init()
        allocate (x(n), direction(n), variables(n), tangents(n))
        do i = 1, n
            write (index_text, "(i0)") i
            x(i) = sym(a, prefix//"x"//trim(index_text))
            direction(i) = sym(a, prefix//"v"//trim(index_text))
            variables(i) = x(i)
            tangents(i) = direction(i)
            if (i == 1) then
                sum_x = x(i)
                value = sin(x(i))
            else
                sum_x = sum_x + x(i)
                value = value + sin(x(i))
            end if
        end do
        value = value + sum_x**2/2
        allocate (cotangent(1))
        cotangent(1) = sym(a, prefix//"u")
        value_root(1) = value
        products = vjp(value_root, variables, cotangent)
        forward = jvp(value_root, variables, tangents)
        allocate (roots(n + 2))
        roots(1) = value
        roots(2) = forward(1)
        roots(3:) = products
        operations = count_operations(roots)
        total = operations%total
    end function product_operations

    subroutine test_pure_procedure()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code

        call a%init()
        roots(1) = parsed(a, "x*x")
        spec = spec_for("k", X_ARGS, R_OUT)
        spec%pure_procedure = .true.
        code = chars(emit_kernel(roots, spec))
        call ok("pure procedure prefix", &
            index(code, "pure subroutine k") > 0)
    end subroutine test_pure_procedure

    subroutine test_undeclared_symbol_is_refused()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code
        logical :: accepted

        call a%init()
        roots(1) = parsed(a, "x + undeclared_parameter")
        spec = spec_for("k", X_ARGS, R_OUT)
        code = chars(emit_kernel(roots, spec, accepted))
        call ok("undeclared kernel symbol is refused", .not. accepted)
        call ok("refused kernel source is empty", len(code) == 0)
    end subroutine test_undeclared_symbol_is_refused

    subroutine test_fortran_symbol_case_is_ignored()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code
        logical :: accepted
        character(len=7) :: case_args(2)

        call a%init()
        roots(1) = parsed(a, "Phi_eff + x")
        case_args(1) = "phi_eff"
        case_args(2) = "x"
        spec = spec_for("k", case_args, R_OUT)
        code = chars(emit_kernel(roots, spec, accepted))
        call ok("Fortran kernel symbols match inputs case-insensitively", &
            accepted .and. len(code) > 0)
    end subroutine test_fortran_symbol_case_is_ignored

    subroutine test_fortran_symbol_name_boundary()
        type(arena_t), target :: a
        type(expr_t) :: roots(1), gamma_upper, gamma_lower, b_upper, b_lower
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code, repeat_code, message
        logical :: accepted
        integer :: unit, ios, stat
        character(len=1) :: one_arg(1)

        call a%init()
        roots(1) = sym(a, "\[Alpha]")
        one_arg(1) = "x"
        spec = spec_for("invalid_name", one_arg, R_OUT)
        code = chars(emit_kernel(roots, spec, accepted, message=message))
        call ok("invalid Wolfram character name is refused", .not. accepted)
        call ok("invalid Wolfram character name has a diagnostic", &
            index(message, "\[Alpha]") > 0 .and. len(code) == 0)

        call a%clear()
        call a%init()
        roots(1) = sym(a, "Global`x")
        code = chars(emit_kernel(roots, spec, accepted, message=message))
        call ok("invalid Wolfram context name is refused", .not. accepted)
        call ok("invalid Wolfram context name has a diagnostic", &
            index(message, "Global`x") > 0 .and. len(code) == 0)

        call a%clear()
        call a%init()
        gamma_upper = sym(a, "Gamma")
        gamma_lower = sym(a, "gamma")
        b_upper = sym(a, "B")
        b_lower = sym(a, "b")
        roots(1) = gamma_upper + gamma_lower + b_upper - b_lower
        spec%name = str("case_collision")
        deallocate (spec%args, spec%outputs)
        allocate (spec%args(4), spec%outputs(1))
        spec%args(1) = str("Gamma")
        spec%args(2) = str("gamma")
        spec%args(3) = str("B")
        spec%args(4) = str("b")
        spec%outputs(1) = str("r")
        spec%generator = str("test_fortsym_kernel")
        code = chars(emit_kernel(roots, spec, accepted, message=message))
        call ok("case-colliding Fortran symbols are accepted", accepted)
        call ok("case collision has a deterministic mapping comment", &
            index(code, "Gamma -> gamma__1") > 0 .and. &
            index(code, "B -> b__1") > 0)
        repeat_code = chars(emit_kernel(roots, spec, message=message))
        call ok("case collision emission is deterministic", code == repeat_code)

        open (newunit=unit, file="./fortsym_case_collision.f90", &
            status="replace", action="write", iostat=ios)
        call ok("case collision fixture opens", ios == 0)
        if (ios /= 0) return
        write (unit, "(a)") code
        write (unit, "(a)") "program drive_case_collision"
        write (unit, "(a)") "  use, intrinsic :: iso_fortran_env, only: real64"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  real(real64) :: r"
        write (unit, "(a)") "  call case_collision(2.0_real64, 3.0_real64, 5.0_real64, 7.0_real64, r)"
        write (unit, "(a)") "  if (abs(r - 3.0_real64) > 1.0e-14_real64) error stop 1"
        write (unit, "(a)") "end program drive_case_collision"
        close (unit)
        call execute_command_line( &
            "gfortran -o ./fortsym_case_collision ./fortsym_case_collision.f90 "// &
            "> ./fortsym_case_collision.log 2>&1", wait=.true., exitstat=stat)
        call ok("case-collision Fortran compiles", stat == 0)
        if (stat /= 0) return
        call execute_command_line("./fortsym_case_collision", wait=.true., &
            exitstat=stat)
        call ok("case-collision kernel preserves distinct values", stat == 0)
    end subroutine test_fortran_symbol_name_boundary

    !> A temporary must be assigned before anything uses it.
    subroutine test_ordering_is_topological()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        character(:), allocatable :: code
        integer :: def1, def2, use_in_2

        call a%init()
        ! exp(x+y) is shared, and sin of it is shared too, so one temporary must
        ! depend on the other.
        roots(1) = parsed(a, &
            "sin(exp(x + y))*sin(exp(x + y)) + exp(x + y) + sin(exp(x + y))")
        code = chars(emit_kernel(roots, spec_for("k", XY_ARGS, R_OUT)))

        def1 = index(code, "    exp_x_p_y = ")
        def2 = index(code, "    sin_exp_x_p_y = ")
        call ok("two temporaries generated", def1 > 0 .and. def2 > 0)

        if (def1 > 0 .and. def2 > 0) then
            ! sin(exp(x + y)) must be defined after exp(x + y), which it reads.
            call ok("temporaries defined in order", def1 < def2)
            use_in_2 = index(code(def2:), "= sin(exp_x_p_y)")
            if (use_in_2 > 0) then
                call ok("dependency defined before use", def1 < def2)
            end if
        end if
    end subroutine test_ordering_is_topological

    !> Long statements must be continued, and never broken inside a literal.
    subroutine test_line_wrapping()
        type(kernel_spec_t) :: spec
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(expr_t) :: variables(5), values(4), cotangents(4), products(5)
        type(native_engine_t) :: engine
        type(engine_result_t) :: simplified
        character(:), allocatable :: code
        character(len=4) :: long_args(20), short_args(8)
        character(len=12) :: product_args(9), product_outputs(5)
        integer :: longest, k

        call a%init()
        roots(1) = parsed(a, &
            "aaaa*bbbb + cccc*dddd + eeee*ffff + gggg*hhhh + iiii*jjjj + "// &
            "kkkk*llll + mmmm*nnnn + oooo*pppp + qqqq*rrrr + ssss*tttt")
        long_args = [character(len=4) :: "aaaa", "bbbb", "cccc", "dddd", &
            "eeee", "ffff", "gggg", "hhhh", "iiii", "jjjj", "kkkk", &
            "llll", "mmmm", "nnnn", "oooo", "pppp", "qqqq", "rrrr", &
            "ssss", "tttt"]
        code = chars(emit_kernel(roots, spec_for("k", long_args, R_OUT)))

        call ok("long statement is continued", index(code, "&") > 0)

        longest = longest_line(code)
        call ok("lines stay within the Fortran limit", longest <= 132)

        ! A break inside an exponent would change the constant's value.
        call a%clear()
        call a%init()
        roots(1) = parsed(a, &
            "1.0e-8*aaaa + 1.0e-8*bbbb + 1.0e-8*cccc + 1.0e-8*dddd + "// &
            "1.0e-8*eeee + 1.0e-8*ffff + 1.0e-8*gggg + 1.0e-8*hhhh")
        short_args = [character(len=4) :: "aaaa", "bbbb", "cccc", "dddd", &
            "eeee", "ffff", "gggg", "hhhh"]
        code = chars(emit_kernel(roots, spec_for("k", short_args, R_OUT)))
        call ok("never breaks inside an exponent", index(code, "e- &") == 0)
        call ok("never breaks after an exponent sign", index(code, "e-&") == 0)

        ! The power operator is a two-character token.  Splitting it would
        ! turn valid `x**2` into the invalid continuation `x* &` / `*2`.
        call a%clear()
        call a%init()
        variables(1) = sym(a, "target")
        variables(2) = sym(a, "node_1")
        variables(3) = sym(a, "node_2")
        variables(4) = sym(a, "node_3")
        variables(5) = sym(a, "node_4")
        values(1) = (variables(1) - variables(3))*(variables(1) - variables(4))* &
            (variables(1) - variables(5))/ &
            ((variables(2) - variables(3))*(variables(2) - variables(4))* &
            (variables(2) - variables(5)))
        values(2) = (variables(1) - variables(2))*(variables(1) - variables(4))* &
            (variables(1) - variables(5))/ &
            ((variables(3) - variables(2))*(variables(3) - variables(4))* &
            (variables(3) - variables(5)))
        values(3) = (variables(1) - variables(2))*(variables(1) - variables(3))* &
            (variables(1) - variables(5))/ &
            ((variables(4) - variables(2))*(variables(4) - variables(3))* &
            (variables(4) - variables(5)))
        values(4) = (variables(1) - variables(2))*(variables(1) - variables(3))* &
            (variables(1) - variables(4))/ &
            ((variables(5) - variables(2))*(variables(5) - variables(3))* &
            (variables(5) - variables(4)))
        cotangents(1) = sym(a, "weight_1_bar")
        cotangents(2) = sym(a, "weight_2_bar")
        cotangents(3) = sym(a, "weight_3_bar")
        cotangents(4) = sym(a, "weight_4_bar")
        product_args(1) = "target"
        product_args(2) = "node_1"
        product_args(3) = "node_2"
        product_args(4) = "node_3"
        product_args(5) = "node_4"
        product_args(6) = "weight_1_bar"
        product_args(7) = "weight_2_bar"
        product_args(8) = "weight_3_bar"
        product_args(9) = "weight_4_bar"
        product_outputs(1) = "target_bar"
        product_outputs(2) = "node_1_bar"
        product_outputs(3) = "node_2_bar"
        product_outputs(4) = "node_3_bar"
        product_outputs(5) = "node_4_bar"
        products = vjp(values, variables, cotangents)
        engine = make_native_engine(a)
        do k = 1, size(products)
            simplified = engine%simplify(products(k))
            call ok("cubic VJP simplification succeeds", simplified%ok)
            if (simplified%ok) products(k) = simplified%value
        end do
        ! Shared products leave no power in the optimized form.
        spec = spec_for("k", product_args, product_outputs)
        spec%exact = .true.
        code = chars(emit_kernel(products, spec))
        call ok("power operator is exercised", index(code, "**") > 0)
        call ok("never splits the power operator", .not. contains_split_power(code))
    end subroutine test_line_wrapping

    subroutine test_long_interface_wrapping()
        integer, parameter :: emitter_line_limit = 100
        type(arena_t), target :: a
        type(expr_t) :: roots(9)
        type(kernel_spec_t) :: spec
        character(3) :: args(18), outputs(9)
        character(:), allocatable :: code
        integer :: k

        call a%init()
        do k = 1, size(args)
            write (args(k), "(a,i0)") "a", k
        end do
        do k = 1, size(outputs)
            write (outputs(k), "(a,i0)") "r", k
            roots(k) = parsed(a, trim(args(k)))
        end do
        spec = spec_for("long_generated_kernel", args, outputs)
        code = chars(emit_kernel(roots, spec))
        call ok("long interface stays within emitter line limit", &
            longest_line(code) <= emitter_line_limit)
        call ok("continuation indentation has no carried source blank", &
            index(code, new_line("a")//"         a") == 0)
    end subroutine test_long_interface_wrapping

    function longest_line(text) result(n)
        character(*), intent(in) :: text
        integer                  :: n
        integer :: start, k
        n = 0
        start = 1
        do k = 1, len(text)
            if (text(k:k) == new_line("a")) then
                n = max(n, k - start)
                start = k + 1
            end if
        end do
        n = max(n, len(text) - start + 1)
    end function longest_line

    !> Detect a continuation placed between the two characters of `**`, without
    !> depending on the emitter's current continuation indentation.
    logical function contains_split_power(text) result(found)
        character(*), intent(in) :: text
        integer :: start, mark, k

        found = .false.
        start = 1
        do
            mark = index(text(start:), "* &")
            if (mark == 0) return
            k = start + mark + 2
            do while (k <= len(text) .and. text(k:k) == new_line("a"))
                k = k + 1
            end do
            do while (k <= len(text) .and. text(k:k) == " ")
                k = k + 1
            end do
            if (k <= len(text) .and. text(k:k) == "*") then
                found = .true.
                return
            end if
            start = start + mark + 2
        end do
    end function contains_split_power

    subroutine test_snippet_mode()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: sp
        character(:), allocatable :: code

        call a%init()
        roots(1) = parsed(a, "x*y + 1")
        sp = spec_for("k", XY_ARGS, R_OUT)
        sp%mode = KERNEL_SNIPPET
        code = chars(emit_kernel(roots, sp))

        ! A snippet is spliced into an existing scope, so it must contribute
        ! statements and nothing else.
        call ok("snippet has no subroutine header", &
            index(code, "subroutine") == 0)
        call ok("snippet has no declarations", index(code, "real(dp)") == 0)
        call ok("snippet assigns the output", index(code, "r = ") > 0)
        call ok("snippet still records its generator", &
            index(code, "gen_test") > 0)

        ! The host may type temporaries by their first letter, as KiLCA's
        ! implicit real(dp) (s-t) does, so snippet temporaries start with t_.
        roots(1) = parsed(a, "sin(x*y) + sin(x*y)**2")
        code = chars(emit_kernel(roots, sp))
        call ok("snippet temporary starts with t_", &
            index(code, "t_sin_x_y = sin(x*y)") > 0)
    end subroutine test_snippet_mode

    !> The default kernel computes b**(-3/2) with one square root and no
    !> pow, multiplies by 0.1 instead of dividing by 10, and computes
    !> sqrt(2/pi) once into a named constant; `exact` keeps the quotients.
    subroutine test_fast_form_is_default()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: sp
        character(:), allocatable :: code

        call a%init()
        roots(1) = parsed(a, "x*(x**2 + y**2)**(-3/2) + sqrt(2/pi)*y + x/10")
        sp = spec_for("k", XY_ARGS, R_OUT)
        code = chars(emit_kernel(roots, sp))
        call ok("fast form has one square root", count_substring(code, "sqrt(") == 1)
        call ok("fast form has no rational power", index(code, "**(-") == 0 .and. &
            index(code, "1.5") == 0)
        call ok("fast form multiplies by 0.1", index(code, "0.1_dp") > 0 .and. &
            index(code, "/10") == 0)
        call ok("fast form names sqrt(2/pi)", &
            index(code, "sqrt_two_inv_pi = 0.7978845608028654_dp") > 0)
        sp%exact = .true.
        code = chars(emit_kernel(roots, sp))
        call ok("exact form keeps the rational power", &
            index(code, "(-3.0_dp/2.0_dp)") > 0)

    end subroutine test_fast_form_is_default

    !> d/dy of x/(4*pi*y*sqrt(y)) is -3*x/(8*pi)*y**(-5/2). The fast kernel
    !> merges y and sqrt(y) into one power of 1/sqrt(y), multiplies by a
    !> named positive constant, uses every temporary it declares, and
    !> agrees with the closed form when compiled.
    subroutine test_fast_form_merges_roots()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        character(:), allocatable :: code, names
        integer :: unit, ios, stat, k, first, last
        real(dp) :: got, want, xv, yv
        logical :: agreed, used

        call a%init()
        roots(1) = diff(parsed(a, "x/(4*pi*y*sqrt(y))"), sym(a, "y"))
        code = chars(emit_kernel(roots, spec_for("k", XY_ARGS, R_OUT)))
        call ok("merged roots take one square root", count_substring(code, "sqrt(") == 1)
        call ok("merged roots divide only once", count_substring(code, "/") == 1)
        call ok("merged roots fold pi into one constant", count_word(code, "pi") == 0)
        first = index(code, "real(dp) :: ", back=.true.) + len("real(dp) :: ")
        last = first + index(code(first:), new_line("a")) - 2
        names = code(first:last)//","
        used = .true.
        do while (len(names) > 1)
            k = index(names, ",")
            if (count_word(code, trim(adjustl(names(:k - 1)))) < 3) then
                used = .false.
                print *, "   unused temporary ", trim(adjustl(names(:k - 1)))
            end if
            names = names(k + 1:)
        end do
        call ok("merged roots use every temporary", used)

        open (newunit=unit, file="./fortsym_roots_kernel.f90", &
            status="replace", action="write", iostat=ios)
        if (ios /= 0) then
            call ok("merged-roots kernel written", .false.)
            return
        end if
        write (unit, "(a)") code
        write (unit, "(a)") "program drive"
        write (unit, "(a)") "  use, intrinsic :: iso_fortran_env, only: dp => real64"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  real(dp) :: r"
        write (unit, "(a)") "  integer :: i"
        write (unit, "(a)") "  do i = 1, 5"
        write (unit, "(a)") "    call k(0.3_dp*i - 1.0_dp, 0.7_dp*i, r)"
        write (unit, "(a)") "    write(*,'(es24.16)') r"
        write (unit, "(a)") "  end do"
        write (unit, "(a)") "end program drive"
        close (unit)
        call execute_command_line("gfortran -o ./fortsym_roots_kernel "// &
            "./fortsym_roots_kernel.f90 > ./fortsym_roots_kernel.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("merged-roots kernel compiles", stat == 0)
        if (stat /= 0) return
        call execute_command_line("./fortsym_roots_kernel > ./fortsym_roots_kernel.out", &
            wait=.true., exitstat=stat)
        open (newunit=unit, file="./fortsym_roots_kernel.out", status="old", &
            action="read", iostat=ios)
        agreed = stat == 0 .and. ios == 0
        do k = 1, 5
            if (.not. agreed) exit
            read (unit, *, iostat=ios) got
            xv = 0.3_dp*k - 1.0_dp
            yv = 0.7_dp*k
            want = -3*xv/(8*acos(-1.0_dp))*yv**(-2.5_dp)
            agreed = ios == 0 .and. abs(got - want) <= 1.0e-14_dp*abs(want)
        end do
        if (ios == 0) close (unit)
        call ok("merged-roots kernel agrees with the closed form", agreed)
    end subroutine test_fast_form_merges_roots

    !> Occurrences of `word` in `text` as a whole identifier.
    integer function count_word(text, word) result(n)
        character(*), intent(in) :: text, word
        integer :: at, from
        character(*), parameter :: ID = &
            "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_"

        n = 0
        from = 1
        do
            at = index(text(from:), word)
            if (at == 0) exit
            at = from + at - 1
            from = at + len(word)
            if (at > 1) then
                if (index(ID, text(at - 1:at - 1)) > 0) cycle
            end if
            if (from <= len(text)) then
                if (index(ID, text(from:from)) > 0) cycle
            end if
            n = n + 1
        end do
    end function count_word

    !> A temporary is named after its value, and an argument that already
    !> has that name keeps it.
    subroutine test_temporary_names_avoid_arguments()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        character(:), allocatable :: code

        call a%init()
        roots(1) = parsed(a, "sin(x*y) + sin(x*y)**2 + sin_x_y")
        code = chars(emit_kernel(roots, spec_for("k", &
            [character(7) :: "x", "y", "sin_x_y"], R_OUT)))
        call ok("temporary named after its value avoids the argument", &
            index(code, "sin_x_y_2 = sin(x*y)") > 0)
        call ok("argument keeps its name", index(code, "intent(in) :: x, y, sin_x_y") > 0)
    end subroutine test_temporary_names_avoid_arguments

    !> The real check: compile the generated kernel and compare it numerically
    !> against a hand-written evaluation of the same formula.
    subroutine test_generated_kernel_compiles_and_agrees()
        type(arena_t), target :: a
        type(expr_t) :: roots(1)
        character(:), allocatable :: code
        integer :: unit, ios, stat
        real(dp) :: got, want, xv, yv
        integer :: k
        logical :: agreed
        character(:), allocatable :: huge_numerator, huge_denominator

        call a%init()
        roots(1) = parsed(a, &
            "sin(x*y)**2 + cos(x*y) + exp(x)/(1 + y**2) - 3*x/(y + 1)")
        ! Independent exact projections: (-2^64)*2^-64 = -1, while
        ! -10^400/(10^400+1) rounds nearest-even to -1. Their product, scaled
        ! by 2^-64, is +1, independently checking even sign parity. This
        ! exercises negative arbitrary integers and rationals through emitted,
        ! compiled Fortran rather than comparing source text.
        huge_numerator = "1"//repeat("0", 400)
        huge_denominator = "1"//repeat("0", 399)//"1"
        roots(1) = roots(1) + &
            exact(a, "-18446744073709551616")*&
            real_expr(a, 2.0_dp**(-64)) + &
            exact(a, "-"//huge_numerator//"/"//huge_denominator) + &
            exact(a, "-18446744073709551616")*&
            exact(a, "-"//huge_numerator//"/"//huge_denominator)*&
            real_expr(a, 2.0_dp**(-64))
        code = chars(emit_kernel(roots, spec_for("k", XY_ARGS, R_OUT)))

        open (newunit=unit, file="./fortsym_gen_kernel.f90", &
            status="replace", action="write", iostat=ios)
        if (ios /= 0) then
            nfail = nfail + 1
            print *, "FAIL could not write generated kernel"
            return
        end if
        write (unit, "(a)") code
        write (unit, "(a)") "program drive"
        write (unit, "(a)") "  use, intrinsic :: iso_fortran_env, only: dp => real64"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  real(dp) :: x, y, r"
        write (unit, "(a)") "  integer :: i, j"
        write (unit, "(a)") "  do i = 1, 5"
        write (unit, "(a)") "  do j = 1, 5"
        write (unit, "(a)") "    x = 0.1_dp*i"
        write (unit, "(a)") "    y = 0.1_dp*j"
        write (unit, "(a)") "    call k(x, y, r)"
        write (unit, "(a)") "    write(*,'(es24.16)') r"
        write (unit, "(a)") "  end do"
        write (unit, "(a)") "  end do"
        write (unit, "(a)") "end program drive"
        close (unit)

        call execute_command_line( &
            "gfortran -o ./fortsym_gen_kernel ./fortsym_gen_kernel.f90"// &
            " > ./fortsym_gen_kernel.log 2>&1", wait=.true., exitstat=stat)
        call ok("generated kernel compiles", stat == 0)
        if (stat /= 0) then
            print *, "   see ./fortsym_gen_kernel.log"
            return
        end if

        call execute_command_line( &
            "./fortsym_gen_kernel > ./fortsym_gen_kernel.out 2>&1", &
            wait=.true., exitstat=stat)
        call ok("generated kernel runs", stat == 0)
        if (stat /= 0) return

        open (newunit=unit, file="./fortsym_gen_kernel.out", &
            status="old", action="read", iostat=ios)
        if (ios /= 0) then
            nfail = nfail + 1
            return
        end if

        agreed = .true.
        do k = 1, 25
            read (unit, *, iostat=ios) got
            if (ios /= 0) exit
            xv = 0.1_dp*(1 + (k - 1)/5)
            yv = 0.1_dp*(1 + mod(k - 1, 5))
            want = sin(xv*yv)**2 + cos(xv*yv) + exp(xv)/(1 + yv**2) &
                - 3*xv/(yv + 1) - 1.0_dp
            if (abs(got - want) > 1.0e-13_dp*max(1.0_dp, abs(want))) then
                agreed = .false.
                print *, "   mismatch at x=", xv, " y=", yv
                print *, "   got ", got, " want ", want
            end if
        end do
        close (unit)

        call ok("generated kernel agrees numerically", agreed)
    end subroutine test_generated_kernel_compiles_and_agrees

    !> Opaque applied functions are only valid when a consumer supplies their
    !> representation.  This fixture checks the three supported shapes: a
    !> procedure call, an array element, and a packed symmetric Hessian entry.
    !> The executable also compares the emitted first and mixed derivatives
    !> with finite differences of an independent evaluator.
    subroutine test_applied_function_bindings()
        type(arena_t), target :: a
        type(expr_t) :: r, theta, phi, call_args(3), aph
        type(expr_t) :: roots(4), d1, d12, d21
        type(kernel_spec_t) :: spec
        type(context_t) :: ctx, unbound
        type(str_t) :: source
        integer :: unit, ios, stat
        logical :: good

        call ctx%open()
        call a%init()
        r = sym(a, "r")
        theta = sym(a, "th")
        phi = sym(a, "ph")
        call_args(1) = r
        call_args(2) = theta
        call_args(3) = phi
        aph = func("Aph", call_args)
        d1 = partial_derivative(aph, 1)
        d12 = partial_derivative(d1, 2)
        d21 = partial_derivative(partial_derivative(aph, 2), 1)
        roots(1) = aph
        roots(2) = d1
        roots(3) = d12
        roots(4) = d21

        call bind(aph, members("consumer_Aph(%args%)", "f%dAph", "f%d2Aph"))

        spec%name = str("bound_applied_function")
        spec%mode = KERNEL_SNIPPET
        spec%cse_level = CSE_NONE
        allocate (spec%args(3), spec%outputs(4))
        spec%args(1) = str("r")
        spec%args(2) = str("th")
        spec%args(3) = str("ph")
        spec%outputs(1) = str("out1")
        spec%outputs(2) = str("out2")
        spec%outputs(3) = str("out12")
        spec%outputs(4) = str("out21")
        source = emit_kernel(roots, spec, good)
        call ok("applied function expressions are representable", good)
        call ok("applied function bindings emit", len(chars(source)) > 0)
        call ok("applied function binding expands call arguments", &
            index(chars(source), "consumer_Aph(r, th, ph)") > 0)
        call ok("first derivative binding emits array element", &
            index(chars(source), "f%dAph(1)") > 0)
        call ok("mixed derivative bindings use one symmetric slot", &
            index(chars(source), "f%d2Aph(2)") > 0 .and. &
            count_substring(chars(source), "f%d2Aph(2)") == 2)

        call unbound%open()
        source = emit_kernel(roots, spec, good)
        call ok("unbound applied function is refused", .not. good .and. len(chars(source)) == 0)
        call unbound%close()
        source = emit_kernel(roots, spec, good)
        call ok("applied bindings remain usable after refusal", good)

        open (newunit=unit, file="./fortsym_applied_bindings.f90", &
            status="replace", action="write", iostat=ios)
        call ok("applied binding fixture opens", ios == 0)
        if (ios /= 0) return
        write (unit, "(a)") "program drive_applied_bindings"
        write (unit, "(a)") "  use, intrinsic :: iso_fortran_env, only: dp => real64"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  type :: field_t"
        write (unit, "(a)") "    real(dp) :: dAph(3), d2Aph(6)"
        write (unit, "(a)") "  end type field_t"
        write (unit, "(a)") "  type(field_t) :: f"
        write (unit, "(a)") "  real(dp) :: r, th, ph, h, out1, out2, out12, out21"
        write (unit, "(a)") "  real(dp) :: fd1, fd12"
        write (unit, "(a)") "  r = 0.7_dp; th = 0.4_dp; ph = -0.2_dp"
        write (unit, "(a)") "  f%dAph = [2.0_dp*r + th, r + 2.0_dp*th, cos(ph)]"
        write (unit, "(a)") "  f%d2Aph = [2.0_dp, 1.0_dp, 0.0_dp, 2.0_dp, 0.0_dp, -sin(ph)]"
        write (unit, "(a)") chars(source)
        write (unit, "(a)") "  h = 1.0e-4_dp"
        write (unit, "(a)") "  fd1 = (consumer_Aph(r+h,th,ph)-consumer_Aph(r-h,th,ph))/(2.0_dp*h)"
        write (unit, "(a)") "  fd12 = (consumer_Aph(r+h,th+h,ph)-consumer_Aph(r+h,th-h,ph) &"
        write (unit, "(a)") "      - consumer_Aph(r-h,th+h,ph)+consumer_Aph(r-h,th-h,ph))/(4.0_dp*h*h)"
        write (unit, "(a)") "  if (abs(out1-consumer_Aph(r,th,ph)) > 1.0e-13_dp) error stop 1"
        write (unit, "(a)") "  if (abs(out2-fd1) > 1.0e-8_dp) error stop 1"
        write (unit, "(a)") "  if (abs(out12-fd12) > 1.0e-7_dp) error stop 1"
        write (unit, "(a)") "  if (abs(out12-out21) > 1.0e-13_dp) error stop 1"
        write (unit, "(a)") "contains"
        write (unit, "(a)") "  real(dp) function consumer_Aph(x, y, z)"
        write (unit, "(a)") "    real(dp), intent(in) :: x, y, z"
        write (unit, "(a)") "    consumer_Aph = x*x + x*y + y*y + sin(z)"
        write (unit, "(a)") "  end function consumer_Aph"
        write (unit, "(a)") "end program drive_applied_bindings"
        close (unit)

        call execute_command_line( &
            "gfortran -o ./fortsym_applied_bindings "// &
            "./fortsym_applied_bindings.f90 > ./fortsym_applied_bindings.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("bound applied-function snippet compiles", stat == 0)
        if (stat == 0) then
            call execute_command_line("./fortsym_applied_bindings", &
                wait=.true., exitstat=stat)
            call ok("bound applied-function snippet matches finite differences", stat == 0)
        end if
        call ctx%close()
    end subroutine test_applied_function_bindings

    !> A binding without `%args%` prints no call arguments, so symbols and
    !> subexpressions that occur only there are neither required as inputs nor
    !> given temporaries. An `%args%` binding still prints them and is refused
    !> when they are undeclared.
    subroutine test_bound_function_arguments_omitted()
        type(arena_t), target :: a
        type(expr_t) :: rho, theta, phi, call_args(3), radius, potential, rho2
        type(expr_t) :: roots(2)
        type(kernel_spec_t) :: spec
        type(context_t) :: ctx
        type(str_t) :: source
        logical :: good
        character(:), allocatable :: message

        call ctx%open()
        call a%init()
        rho = sym(a, "rho")
        theta = sym(a, "theta")
        phi = sym(a, "phi")
        call_args(1) = rho
        call_args(2) = theta
        call_args(3) = phi
        radius = func("R", call_args)
        rho2 = rho**2
        potential = func("AP", [rho2])
        roots(1) = radius*rho + partial_derivative(radius, 2)
        roots(2) = potential + partial_derivative(potential, 1)*rho

        spec%name = str("bound_without_arguments")
        spec%temp_prefix = str("tmp_")
        allocate (spec%args(1), spec%outputs(2))
        spec%args(1) = str("rho")
        spec%outputs(1) = str("out_r")
        spec%outputs(2) = str("out_a")
        call bind(radius, listed([character(5) :: "r_val", "", "r_t"]))
        call bind(potential, listed([character(4) :: "ap", "ap_p"]))
        source = emit_kernel(roots, spec, good, message=message)
        call ok("binding without %args% ignores undeclared call arguments", good)
        call ok("binding without %args% emits replacements", &
            index(chars(source), "r_val") > 0 .and. index(chars(source), "r_t") > 0 &
            .and. index(chars(source), "ap_p") > 0)
        call ok("unprinted call arguments are not emitted", &
            index(chars(source), "theta") == 0 .and. index(chars(source), "phi") == 0)
        call ok("subexpression only inside unprinted arguments gets no temporary", &
            index(chars(source), "tmp_") == 0 .and. index(chars(source), "rho**2") == 0)

        call bind(radius, listed(["r_fn(%args%)"]))
        source = emit_kernel(roots, spec, good, message=message)
        call ok("%args% binding with undeclared argument is refused", &
            .not. good .and. len(chars(source)) == 0 .and. &
            index(message, "theta") > 0)
        call ctx%close()
    end subroutine test_bound_function_arguments_omitted

    !> Piecewise emission is checked at both sides of every branch boundary
    !> against the direct definition, including the first-true branch rule.
    subroutine test_piecewise_kernel_compiles_and_agrees()
        type(arena_t), target :: a
        type(expr_t) :: x, zero, one, minus_one, branch_list, pair1, pair2
        type(expr_t) :: condition1, condition2, piecewise, roots(1)
        type(expr_t) :: pair_args(2), condition_args(2), branch_args(2)
        type(expr_t) :: piecewise_args(2), closed_branch_args(1)
        type(expr_t) :: closed_piecewise_args(2), closed_condition, closed_pair
        type(expr_t) :: closed_branch, closed_piecewise
        type(expr_t) :: if_args(3), boole_args(1), if_expression, boole_expression
        type(kernel_spec_t) :: spec
        type(native_engine_t) :: engine
        type(engine_result_t) :: simplified, derivative
        character(:), allocatable :: code
        integer :: unit, ios, stat
        logical :: good

        call a%init()
        x = sym(a, "x")
        zero = num(a, 0)
        one = num(a, 1)
        minus_one = num(a, -1)
        pair_args(1) = minus_one
        condition_args(1) = x
        condition_args(2) = zero
        condition1 = func("Less", condition_args)
        pair_args(2) = condition1
        pair1 = func("List", pair_args)
        pair_args(1) = x*x
        condition_args(2) = one
        condition2 = func("LessEqual", condition_args)
        pair_args(2) = condition2
        pair2 = func("List", pair_args)
        branch_args(1) = pair1
        branch_args(2) = pair2
        branch_list = func("List", branch_args)
        piecewise_args(1) = branch_list
        piecewise_args(2) = num(a, 2)
        piecewise = func("Piecewise", piecewise_args)
        roots(1) = piecewise

        condition_args(1) = zero
        condition_args(2) = one
        closed_condition = func("Less", condition_args)
        pair_args(1) = minus_one
        pair_args(2) = closed_condition
        closed_pair = func("List", pair_args)
        closed_branch_args(1) = closed_pair
        closed_branch = func("List", closed_branch_args)
        closed_piecewise_args(1) = closed_branch
        closed_piecewise_args(2) = num(a, 2)
        closed_piecewise = func("Piecewise", closed_piecewise_args)
        engine = make_native_engine(a)
        simplified = engine%simplify(closed_piecewise)
        call ok("native piecewise simplification discharges exact branch", &
            simplified%ok .and. simplified%value == minus_one)
        derivative = engine%diff(piecewise, x)
        call ok("piecewise differentiation preserves branches", derivative%ok .and. &
            derivative%value%kind() == NK_FUNC .and. &
            chars(derivative%value%name()) == "Piecewise")

        spec = spec_for("piecewise_kernel", X_ARGS, R_OUT)
        spec%cse_level = CSE_NONE
        code = chars(emit_kernel(roots, spec, good))
        call ok("symbolic piecewise is representable", good)
        call ok("piecewise emits ordered merge branches", &
            index(code, "merge(") > 0 .and. index(code, "x < 0") > 0 .and. &
            index(code, "x <= 1") > 0)

        if_args(1) = condition1
        if_args(2) = x*x
        if_args(3) = num(a, 2)
        if_expression = func("If", if_args)
        roots(1) = if_expression
        code = chars(emit_kernel(roots, spec, good))
        call ok("symbolic If emits a merge", good .and. index(code, "merge(") > 0)
        boole_args(1) = condition1
        boole_expression = func("Boole", boole_args)
        roots(1) = boole_expression
        code = chars(emit_kernel(roots, spec, good))
        call ok("symbolic Boole emits a typed merge", good .and. &
            index(code, "merge(1.0_dp, 0.0_dp") > 0)
        roots(1) = piecewise
        code = chars(emit_kernel(roots, spec, good))

        open (newunit=unit, file="./fortsym_piecewise_kernel.f90", &
            status="replace", action="write", iostat=ios)
        call ok("piecewise fixture opens", ios == 0)
        if (ios /= 0) return
        write (unit, "(a)") code
        write (unit, "(a)") "program drive_piecewise"
        write (unit, "(a)") "  use, intrinsic :: iso_fortran_env, only: dp => real64"
        write (unit, "(a)") "  implicit none"
        write (unit, "(a)") "  real(dp) :: x, r"
        write (unit, "(a)") "  x = -2.0_dp; call piecewise_kernel(x, r)"
        write (unit, "(a)") "  if (abs(r + 1.0_dp) > 1.0e-14_dp) error stop 1"
        write (unit, "(a)") "  x = 0.0_dp; call piecewise_kernel(x, r)"
        write (unit, "(a)") "  if (abs(r) > 1.0e-14_dp) error stop 1"
        write (unit, "(a)") "  x = 1.0_dp; call piecewise_kernel(x, r)"
        write (unit, "(a)") "  if (abs(r - 1.0_dp) > 1.0e-14_dp) error stop 1"
        write (unit, "(a)") "  x = 2.0_dp; call piecewise_kernel(x, r)"
        write (unit, "(a)") "  if (abs(r - 2.0_dp) > 1.0e-14_dp) error stop 1"
        write (unit, "(a)") "end program drive_piecewise"
        close (unit)

        call execute_command_line( &
            "gfortran -o ./fortsym_piecewise_kernel "// &
            "./fortsym_piecewise_kernel.f90 > ./fortsym_piecewise_kernel.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("piecewise kernel compiles", stat == 0)
        if (stat == 0) then
            call execute_command_line("./fortsym_piecewise_kernel", &
                wait=.true., exitstat=stat)
            call ok("piecewise kernel matches direct branch oracle", stat == 0)
        end if
    end subroutine test_piecewise_kernel_compiles_and_agrees

    integer function count_substring(text, needle) result(count)
        character(*), intent(in) :: text, needle
        integer :: start, mark

        count = 0
        start = 1
        do while (start <= len(text))
            mark = index(text(start:), needle)
            if (mark == 0) return
            count = count + 1
            start = start + mark + len(needle) - 1
        end do
    end function count_substring

end program test_fortsym_kernel
