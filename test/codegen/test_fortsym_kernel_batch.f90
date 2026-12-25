program test_fortsym_kernel_batch
    ! The declare-simd leaf and the batch kernels: FortGen's from lowered IR
    ! and emit_kernel_batch's from expressions. Generic expressions
    ! (polynomial, rational, transcendental and a symbolic derivative) are
    ! emitted, compiled with gfortran -fopenmp -Wall -Wextra -Werror and run
    ! on 10^6 points at 1, 2 and 8 threads, with FMA contraction off. The
    ! batch loop evaluates the same statements in place, so kernels of + - * /
    ! equal the scalar leaf bitwise. In transcendental kernels gfortran on
    ! glibc may call the vector math library in the vectorised loop, which
    ! agrees with libm to a few ulp.
    use, intrinsic :: iso_fortran_env, only: real64
    use fortsym, only: arena_t, expr_t, sym, num, sin, exp, diff, &
        operator(+), operator(-), operator(*), operator(/), operator(**)
    use fortsym_proc, only: proc_available
    use fortsym_string, only: str_t, str, chars
    use fortsym_kernel_ir, only: kernel_ir_t, lower_kernel_ir
    use fortsym_kernel_emit, only: kernel_emit_spec_t, emit_fortran_kernel_ir, &
        emit_fortran_batch_ir, TARGET_FORTRAN_OPENMP_SIMD, TARGET_FORTRAN_CPU, &
        TARGET_CUDA, target_name
    use fortsym_kernel, only: kernel_spec_t, emit_kernel, emit_kernel_batch, &
        batch_layout_t
    use fortgen_batch_layout, only: GROUP_INPUT, GROUP_OUTPUT
    use fortgen_string, only: fg_str => str
    implicit none

    integer :: nfail = 0
    ! Kernels 1-4 run on a thread team of their own, 5-8 open none.
    integer, parameter :: nk = 8
    character(8), parameter :: kname(nk) = [character(8) :: "kt_poly", "kt_rat", &
        "kt_trans", "kt_dsin", "ku_poly", "ku_rat", "ku_trans", "ku_dsin"]
    integer, parameter :: kexpr(nk) = [1, 2, 3, 4, 1, 2, 3, 4]
    logical, parameter :: kthreaded(nk) = [.true., .true., .true., .true., .false., &
        .false., .false., .false.]
    logical, parameter :: kexact(nk) = [.true., .true., .false., .false., .true., &
        .true., .false., .false.]

    call test_leaf_directive()
    call test_batch_rejections()
    call test_long_batch()
    call test_compiled_batches()
    call test_expression_batches()
    call test_generated_lint()
    call test_threaded_long_names()
    call test_private_compiler()

    if (nfail == 0) then
        print *, "test_fortsym_kernel_batch: all checks passed"
    else
        print *, "test_fortsym_kernel_batch: ", nfail, " check(s) FAILED"
        error stop 1
    end if

contains

    subroutine test_private_compiler()
        type(kernel_ir_t) :: ir
        type(kernel_emit_spec_t) :: spec
        logical :: good
        character(:), allocatable :: src, message
        integer :: unit, status
        if (.not. proc_available('flang-new')) return
        call make_ir(1, ir, good)
        call fill_spec(spec, 'private_poly')
        src = chars(emit_fortran_batch_ir(ir, spec, good, message))
        call ok('private compiler fixture emits', good)
        if (.not. good) return
        open(newunit=unit, file='./fortsym_private_batch.f90', status='replace')
        call write_text(unit, src)
        call write_text(unit, 'program private_oracle')
        call write_text(unit, 'use private_poly_batch_mod')
        call write_text(unit, 'use iso_fortran_env, only: real64')
        call write_text(unit, 'implicit none')
        call write_text(unit, 'real(real64) :: x(257), y(257), r(257), expected(257)')
        call write_text(unit, 'integer :: i')
        call write_text(unit, 'x=[(real(i,real64)/257, i=1,257)]; y=0.125_real64')
        call write_text(unit, 'call private_poly_batch(257,x,y,r,0.5_real64)')
        call write_text(unit, &
            'expected=x**3-2*x*y**2+0.5_real64*y+1')
        call write_text(unit, 'if(maxval(abs(r-expected))>2e-14_real64) stop 1')
        call write_text(unit, 'end program private_oracle')
        close(unit)
        call execute_command_line('flang-new -fopenmp -O2 '// &
            './fortsym_private_batch.f90 -o ./fortsym_private_batch '// &
            '> ./fortsym_private_batch.log 2>&1', exitstat=status)
        call ok('private batch compiles with Flang OpenMP', status == 0)
        if (status /= 0) return
        call execute_command_line('OMP_NUM_THREADS=2 ./fortsym_private_batch', &
            exitstat=status)
        call ok('Flang private batch agrees with independent polynomial', status == 0)
    end subroutine test_private_compiler

    subroutine ok(label, condition)
        character(*), intent(in) :: label
        logical, intent(in) :: condition

        if (.not. condition) then
            nfail = nfail + 1
            print *, "FAIL ", label
        end if
    end subroutine ok

    subroutine make_ir(which, ir, good)
        integer, intent(in) :: which
        type(kernel_ir_t), intent(out) :: ir
        logical, intent(out) :: good
        type(arena_t), target :: arena
        type(expr_t) :: x, y, a, roots(1)
        character(:), allocatable :: message

        call arena%init()
        x = sym(arena, "x")
        y = sym(arena, "y")
        a = sym(arena, "a")
        select case (which)
        case (1)
            roots(1) = x**3 - num(arena, 2)*x*y**2 + a*y + num(arena, 1)
        case (2)
            roots(1) = (x**2 + a)/(x*y + num(arena, 3)) + y/(x**2 + y**2 + num(arena, 1))
        case (3)
            roots(1) = sin(x)*exp(-y*y) + a*exp(x)/(num(arena, 2) + sin(y))
        case default
            roots(1) = diff(sin(x*y)*exp(a*x)/(num(arena, 1) + x**2), x)
        end select
        call lower_kernel_ir(roots, ir, good, message)
    end subroutine make_ir

    subroutine make_roots(which, arena, roots)
        integer, intent(in) :: which
        type(arena_t), target, intent(inout) :: arena
        type(expr_t), intent(out) :: roots(1)
        type(expr_t) :: x, y, a

        x = sym(arena, "x")
        y = sym(arena, "y")
        a = sym(arena, "a")
        select case (which)
        case (1)
            roots(1) = x**3 - num(arena, 2)*x*y**2 + a*y + num(arena, 1)
        case (2)
            roots(1) = (x**2 + a)/(x*y + num(arena, 3)) + y/(x**2 + y**2 + num(arena, 1))
        case (3)
            roots(1) = sin(x)*exp(-y*y) + a*exp(x)/(num(arena, 2) + sin(y))
        case default
            roots(1) = diff(sin(x*y)*exp(a*x)/(num(arena, 1) + x**2), x)
        end select
    end subroutine make_roots

    subroutine fill_spec(spec, name)
        type(kernel_emit_spec_t), intent(out) :: spec
        character(*), intent(in) :: name

        spec%name = str(name)
        allocate (spec%args(3), spec%outputs(1), spec%uniform(1))
        spec%args(1) = str("x")
        spec%args(2) = str("y")
        spec%args(3) = str("a")
        spec%outputs(1) = str("r")
        spec%uniform(1) = str("a")
    end subroutine fill_spec

    subroutine test_leaf_directive()
        type(kernel_ir_t) :: ir
        type(kernel_emit_spec_t) :: spec
        character(:), allocatable :: message, src, cpu
        logical :: good
        integer :: p, q

        call make_ir(1, ir, good)
        call ok("leaf IR lowers", good)
        call fill_spec(spec, "simd_leaf")
        spec%target = TARGET_FORTRAN_OPENMP_SIMD
        spec%pure_procedure = .true.
        src = chars(emit_fortran_kernel_ir(ir, spec, good, message))
        call ok("simd target is accepted", good)
        call ok("simd target name is stable", &
            target_name(TARGET_FORTRAN_OPENMP_SIMD) == "fortran_openmp_simd")
        p = index(src, "!$omp declare simd uniform(a)")
        q = index(src, "subroutine simd_leaf(")
        call ok("declare simd follows the subroutine statement", &
            p > q .and. q > 0 .and. index(src, "!$acc") == 0 .and. &
            index(src, "declare target") == 0)
        spec%target = TARGET_FORTRAN_CPU
        cpu = chars(emit_fortran_kernel_ir(ir, spec, good, message))
        call ok("simd leaf body equals the CPU leaf body", good .and. &
            index(src, cpu(index(cpu, "implicit none"):)) > 0)
        spec%target = TARGET_FORTRAN_OPENMP_SIMD
        spec%uniform(1) = str("missing")
        src = chars(emit_fortran_kernel_ir(ir, spec, good, message))
        call ok("unknown uniform name is refused", .not. good)
        ! A 63-character name continues the subroutine statement; the
        ! directive must follow the whole statement, not its first line.
        call fill_spec(spec, repeat("long_leaf_", 6)//"abc")
        spec%target = TARGET_FORTRAN_OPENMP_SIMD
        spec%pure_procedure = .true.
        src = chars(emit_fortran_kernel_ir(ir, spec, good, message))
        p = index(src, "!$omp declare simd uniform(a)")
        call ok("declare simd follows a continued subroutine statement", &
            good .and. p > 2 .and. index(src, " &"//new_line("a")) > 0 .and. &
            src(max(1, p - 6):max(1, p - 1)) == ")"//new_line("a")//"    ")
    end subroutine test_leaf_directive

    subroutine test_long_batch()
        type(arena_t), target :: arena
        type(expr_t) :: x, y, a
        type(kernel_ir_t) :: ir
        type(kernel_emit_spec_t) :: spec
        character(:), allocatable :: src, message
        character(*), parameter :: xn = "argument_x_"//repeat("x", 35)
        character(*), parameter :: yn = "argument_y_"//repeat("y", 35)
        character(*), parameter :: an = "uniform_a_"//repeat("a", 35)
        logical :: good
        integer :: unit, mode, first, last, stat

        call arena%init()
        x = sym(arena, xn)
        y = sym(arena, yn)
        a = sym(arena, an)
        call lower_kernel_ir([x + num(arena, 2)*y + a], ir, good, message)
        call ok("wide batch lowers", good)
        spec%name = str("wide_sum")
        spec%args = [str(xn), str(yn), str(an)]
        spec%outputs = [str("r")]
        spec%uniform = [str(an)]
        do mode = 1, 2
            spec%batch_threaded = mode == 2
            src = chars(emit_fortran_batch_ir(ir, spec, good, message))
            call ok("wide batch emits "//message, good)
            if (.not. good) cycle
            first = 1
            do while (first <= len(src))
                last = index(src(first:), new_line("a"))
                if (last == 0) last = len(src) - first + 2
                call ok("every wide batch line fits 132 columns", last - 1 <= 132)
                first = first + last
            end do
            open (newunit=unit, file="wide_batch.f90", status="replace")
            call write_text(unit, src)
            call write_text(unit, "program wide_batch_test")
            call write_text(unit, "use wide_sum_batch_mod")
            call write_text(unit, "use iso_fortran_env, only: real64")
            call write_text(unit, "implicit none")
            call write_text(unit, "real(real64) :: r(2)")
            call write_text(unit, "call wide_sum_batch(2, [1.0_real64, 2.0_real64], &")
            call write_text(unit, "    [3.0_real64, 4.0_real64], r, 5.0_real64)")
            call write_text(unit, "if (any(abs(r - [12.0_real64, 15.0_real64]) > &")
            call write_text(unit, "    0.0_real64)) error stop 2")
            call write_text(unit, "end program wide_batch_test")
            close(unit)
            call execute_command_line("gfortran -std=f2018 -fopenmp "// &
                "-ffree-line-length-132 -Werror=line-truncation "// &
                "wide_batch.f90 -o wide_batch_run > wide_batch_build.log 2>&1", &
                exitstat=stat)
            call ok("wide batch compiles at standard line length", stat == 0)
            if (stat /= 0) cycle
            call execute_command_line("./wide_batch_run", exitstat=stat)
            call ok("wide batch and independent affine oracle agree", stat == 0)
        end do
    end subroutine test_long_batch

    subroutine test_batch_rejections()
        type(kernel_ir_t) :: ir
        type(kernel_emit_spec_t) :: spec
        character(:), allocatable :: message, src
        logical :: good
        integer :: call_at, loop_at

        call make_ir(1, ir, good)
        call fill_spec(spec, "rej")
        spec%target = TARGET_CUDA
        src = chars(emit_fortran_batch_ir(ir, spec, good, message))
        call ok("batch refuses a CUDA target", .not. good)
        call fill_spec(spec, "rej")
        spec%args(1) = str("batch_n")
        src = chars(emit_fortran_batch_ir(ir, spec, good, message))
        call ok("batch refuses a reserved argument name", .not. good)
        call fill_spec(spec, "rej")
        spec%uniform(1) = str("missing")
        src = chars(emit_fortran_batch_ir(ir, spec, good, message))
        call ok("batch refuses a uniform name that is no argument", .not. good)
        call fill_spec(spec, "rej")
        src = chars(emit_fortran_batch_ir(ir, spec, good, message))
        call ok("batch emits", good)
        call_at = index(src, "call rej_columns(batch_hi - batch_lo + 1, x(batch_lo:batch_hi)")
        loop_at = index(src, "do batch_i = 1, batch_n")
        call ok("batch module passes the columns to a loop without a call", &
            index(src, "module rej_batch_mod") > 0 .and. &
            index(src, "subroutine rej_batch(batch_n, x, y, r, a)") > 0 .and. &
            call_at > 0 .and. loop_at > call_at .and. &
            index(src(max(1, loop_at):), "call ") == 0 .and. &
            index(src, "declare simd") == 0)
        call ok("batch defaults to a thread team over blocks of rows", &
            index(src, "!$omp parallel do schedule(static) default(none)") > 0 .and. &
            index(src, "do batch_lo = 1, batch_n, 1024") > 0 .and. &
            index(src, "pure subroutine rej_columns") > 0)
        spec%batch_threaded = .false.
        src = chars(emit_fortran_batch_ir(ir, spec, good, message))
        call ok("unthreaded batch has no thread team", good .and. &
            index(src, "parallel") == 0 .and. &
            index(src, "call rej_columns(batch_n, x, y, a, r)") > 0)
    end subroutine test_batch_rejections

    !> A threaded batch whose directive needs a continuation line compiles,
    !> and a uniform argument named like a driver variable is refused.
    subroutine test_threaded_long_names()
        type(arena_t), target :: arena
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: spec
        type(batch_layout_t) :: layout
        character(:), allocatable :: message, src
        logical :: good
        integer :: unit, stat

        layout%names = [fg_str("coordinates_of_points"), fg_str("values_at_points")]
        layout%roles = [GROUP_INPUT, GROUP_OUTPUT]
        layout%widths = [2, 0]
        layout%arg_group = [1, 1, 0]
        layout%arg_column = [2, 1, 0]
        layout%output_group = [2]
        layout%output_column = [1]
        call arena%init()
        call make_roots(1, arena, roots)
        spec = kernel_spec_t()
        spec%name = str("ke_long")
        spec%args = [str("x"), str("y"), str("a")]
        spec%outputs = [str("r")]
        src = chars(emit_kernel_batch(roots, spec, layout, good, message, threaded=.true.))
        call ok("long threaded batch emits "//message, good)
        open (newunit=unit, file="klong.f90", status="replace", action="write")
        call write_text(unit, src)
        close (unit)
        call execute_command_line("gfortran -fopenmp -fsyntax-only klong.f90", &
            exitstat=stat)
        call ok("wrapped OpenMP directive compiles", stat == 0)
        layout%names = [fg_str("batch_hi"), fg_str("values_at_points")]
        src = chars(emit_kernel_batch(roots, spec, layout, good, message, threaded=.true.))
        call ok("batch refuses a group named batch_hi", .not. good .and. &
            index(message, "batch_hi") > 0)
    end subroutine test_threaded_long_names

    !> fo lint finds nothing in the batches and leaves test_expression_batches
    !> wrote, two of them threaded.
    subroutine test_generated_lint()
        integer :: stat, probe

        ! dash returns 127 for a missing command, which gfortran turns into a
        ! runtime error unless cmdstat is present.
        stat = 1
        ! Without z3, fo reports the disjoint chunks of a threaded batch as a race.
        call execute_command_line("command -v fo > /dev/null 2>&1 && "// &
            "command -v z3 > /dev/null 2>&1", exitstat=stat, cmdstat=probe)
        if (probe /= 0 .or. stat /= 0) then
            print '(a)', "SKIP: fo lint of generated kernels needs fo and z3 on PATH"
            return
        end if
        call execute_command_line("rm -rf kexpr_lint && mkdir -p kexpr_lint/src && "// &
            "cp kexpr_modules.f90 kexpr_lint/src/ && "// &
            "printf 'name = ""kexpr_lint""\n' > kexpr_lint/fpm.toml && "// &
            "cd kexpr_lint && { fo lint --all > lint.txt 2>&1; test $? -le 1; } && "// &
            "grep -qE 'no issues found|compiler warning' lint.txt && "// &
            "! grep -q '\[8[0-9][0-9] ' lint.txt", &
            exitstat=stat)
        if (stat /= 0) call execute_command_line("cat kexpr_lint/lint.txt")
        ! Safety findings fail; compiler warnings depend on the compiler version.
        call ok("generated batches and leaves have no fo lint safety findings", stat == 0)
    end subroutine test_generated_lint

    subroutine write_text(unit, text)
        integer, intent(in) :: unit
        character(*), intent(in) :: text

        write (unit, "(a)") text
    end subroutine write_text

    subroutine test_compiled_batches()
        type(kernel_ir_t) :: ir
        type(kernel_emit_spec_t) :: spec
        character(:), allocatable :: message, src
        logical :: good
        integer :: k, unit, ios, stat, nvec
        character(256) :: line
        character(*), parameter :: flags = "-O3 -fopenmp -ffp-contract=off "// &
            "-Wall -Wextra -Werror -fopt-info-vec"

        ! One module per kernel, written to the current directory.
        open (newunit=unit, file="kbatch_modules.f90", status="replace", &
            action="write", iostat=ios)
        call ok("fixture opens", ios == 0)
        if (ios /= 0) return
        do k = 1, nk
            call make_ir(kexpr(k), ir, good)
            call ok("kernel IR lowers: " // trim(kname(k)), good)
            if (.not. good) cycle
            call fill_spec(spec, trim(kname(k)))
            spec%batch_threaded = kthreaded(k)
            src = chars(emit_fortran_batch_ir(ir, spec, good, message))
            call ok("batch emits: " // trim(kname(k)) // " " // message, good)
            if (good) call write_text(unit, src)
            ! The scalar leaf of the same IR is the bitwise reference.
            spec%name = str(trim(kname(k))//"_leaf")
            src = chars(emit_fortran_kernel_ir(ir, spec, good, message))
            call ok("leaf emits: " // trim(kname(k)) // " " // message, good)
            if (good) call write_text(unit, src)
        end do
        close (unit)

        open (newunit=unit, file="kbatch_main.f90", status="replace", &
            action="write", iostat=ios)
        if (ios /= 0) return
        call write_driver(unit, "kbatch_main", kname, "_leaf", .false., kexact)
        close (unit)

        call execute_command_line("gfortran " // flags // " -o kbatch_run "// &
            "kbatch_modules.f90 kbatch_main.f90 > kbatch_build.log 2>&1", &
            wait=.true., exitstat=stat)
        call ok("generated code compiles -Wall -Wextra -Werror under -fopenmp", &
            stat == 0)
        if (stat /= 0) return
        nvec = 0
        open (newunit=unit, file="kbatch_build.log", status="old", action="read", &
            iostat=ios)
        do while (ios == 0)
            read (unit, "(a)", iostat=ios) line
            if (ios /= 0) exit
            if (index(line, "kbatch_modules.f90") > 0 .and. &
                index(line, "loop vectorized") > 0) nvec = nvec + 1
        end do
        close (unit)
        call ok("vectorisation report lists a vectorised generated loop", nvec > 0)
        call execute_command_line("./kbatch_run", wait=.true., exitstat=stat)
        call ok("batch agrees with the scalar leaf at 1, 2 and 8 threads", stat == 0)
    end subroutine test_compiled_batches

    !> emit_kernel_batch over a rank-two group holding (y, x) and the uniform
    !> a, against emit_kernel's scalar leaf of the same expressions.
    subroutine test_expression_batches()
        character(8), parameter :: names(4) = [character(8) :: "ke_poly", "ke_rat", &
            "ke_trans", "ke_dsin"]
        type(arena_t), target :: arena
        type(expr_t) :: roots(1)
        type(kernel_spec_t) :: spec
        type(batch_layout_t) :: layout
        character(:), allocatable :: message, src
        logical :: good
        integer :: k, unit, stat

        layout%names = [fg_str("xy"), fg_str("val")]
        layout%roles = [GROUP_INPUT, GROUP_OUTPUT]
        layout%widths = [2, 0]
        layout%arg_group = [1, 1, 0]
        layout%arg_column = [2, 1, 0]
        layout%output_group = [2]
        layout%output_column = [1]
        open (newunit=unit, file="kexpr_modules.f90", status="replace", action="write")
        do k = 1, size(names)
            call arena%init()
            call make_roots(k, arena, roots)
            spec = kernel_spec_t()
            spec%name = str(trim(names(k)))
            spec%args = [str("x"), str("y"), str("a")]
            spec%outputs = [str("r")]
            spec%generator = str("test_fortsym_kernel_batch")
            src = chars(emit_kernel_batch(roots, spec, layout, good, message, &
                threaded=k > 2))
            call ok("expression batch emits: "//trim(names(k))//" "//message, good)
            if (.not. good) cycle
            call ok("expression batch loop has no call", &
                index(src(index(src, "do batch_i"):), "call ") == 0)
            call write_text(unit, src)
            spec%name = str(trim(names(k))//"_leaf")
            src = chars(emit_kernel(roots, spec, good))
            call ok("expression leaf emits", good)
            call write_text(unit, src)
        end do
        close (unit)
        spec = kernel_spec_t()
        spec%name = str("ke_bad")
        spec%args = [str("x"), str("y"), str("a")]
        spec%outputs = [str("r")]
        spec%output_shapes = [str("(2)")]
        call arena%init()
        call make_roots(1, arena, roots)
        src = chars(emit_kernel_batch(roots, spec, layout, good, message))
        call ok("expression batch refuses an array output", .not. good)
        open (newunit=unit, file="kexpr_main.f90", status="replace", action="write")
        call write_driver(unit, "kexpr_main", names, "_leaf", .true., &
            [.true., .true., .false., .false.])
        close (unit)
        call execute_command_line("gfortran -O3 -fopenmp -ffp-contract=off "// &
            "-Wall -Wextra -Werror -o kexpr_run kexpr_modules.f90 kexpr_main.f90 "// &
            "> kexpr_build.log 2>&1", exitstat=stat)
        call ok("expression batches compile -Wall -Wextra -Werror", stat == 0)
        if (stat /= 0) return
        call execute_command_line("./kexpr_run", exitstat=stat)
        call ok("expression batches agree with the scalar leaf at 1, 2 and 8 threads", &
            stat == 0)
    end subroutine test_expression_batches

    subroutine write_driver(unit, program, names, leaf_suffix, grouped, exact)
        integer, intent(in) :: unit
        character(*), intent(in) :: program, names(:), leaf_suffix
        logical, intent(in) :: grouped, exact(:)
        integer :: k
        character(:), allocatable :: nm, ref

        call write_text(unit, "program "//program)
        call write_text(unit, "    use, intrinsic :: iso_fortran_env, only: real64, int64")
        call write_text(unit, "    use omp_lib, only: omp_set_num_threads")
        do k = 1, size(names)
            if (.not. grouped) call write_text(unit, "    use " // trim(names(k)) // &
                "_batch_mod")
        end do
        call write_text(unit, "    implicit none")
        call write_text(unit, "    integer, parameter :: n = 1000000")
        call write_text(unit, "    integer, parameter :: threads(3) = [1, 2, 8]")
        call write_text(unit, "    real(real64), allocatable :: x(:), y(:)")
        call write_text(unit, "    real(real64), allocatable :: ref(:), out(:), first(:), xy(:, :)")
        call write_text(unit, "    real(real64) :: a, worst")
        call write_text(unit, "    integer :: i, t")
        call write_text(unit, "    allocate (x(n), y(n), ref(n), out(n), first(n), xy(n, 2))")
        call write_text(unit, "    a = 0.375_real64")
        call write_text(unit, "    do i = 1, n")
        call write_text(unit, "        x(i) = -1.5_real64 + 3.0_real64*real(i, real64)/real(n, real64)")
        call write_text(unit, "        y(i) = 0.25_real64 + 2.0_real64*real(mod(7*i, n), real64)/real(n, real64)")
        call write_text(unit, "    end do")
        call write_text(unit, "    xy(:, 1) = y")
        call write_text(unit, "    xy(:, 2) = x")
        do k = 1, size(names)
            nm = trim(names(k))
            ref = nm // leaf_suffix
            call write_text(unit, "    do i = 1, n")
            call write_text(unit, "        call " // ref // "(x(i), y(i), a, ref(i))")
            call write_text(unit, "    end do")
            call write_text(unit, "    worst = 0.0_real64")
            call write_text(unit, "    do t = 1, size(threads)")
            call write_text(unit, "        call omp_set_num_threads(threads(t))")
            call write_text(unit, "        out = -huge(1.0_real64)")
            if (grouped) then
                call write_text(unit, "        call " // nm // "_batch(n, xy, out, a)")
            else
                call write_text(unit, "        call " // nm // "_batch(n, x, y, out, a)")
            end if
            call write_text(unit, "        worst = max(worst, maxval(abs(out - ref)/max(1.0_real64, abs(ref))))")
            if (exact(k)) then
                call write_text(unit, "        if (any(transfer(out, [0_int64]) /= transfer(ref, [0_int64]))) then")
                call write_text(unit, "            print *, 'MISMATCH " // nm // " threads', threads(t)")
                call write_text(unit, "            error stop 1")
                call write_text(unit, "        end if")
                call write_text(unit, "        if (t == 1) first = out")
                call write_text(unit, &
                    "        if (any(transfer(out, [0_int64]) /= transfer(first, [0_int64]))) error stop 2")
            else
                call write_text(unit, "        if (worst > 1.0e-12_real64) then")
                call write_text(unit, "            print *, 'TOLERANCE " // nm // " threads', threads(t), worst")
                call write_text(unit, "            error stop 3")
                call write_text(unit, "        end if")
            end if
            call write_text(unit, "    end do")
            call write_text(unit, "    print '(a,es10.2)', 'max rel dev " // nm // ": ', worst")
        end do
        call write_text(unit, "end program "//program)
    end subroutine write_driver

end program test_fortsym_kernel_batch
