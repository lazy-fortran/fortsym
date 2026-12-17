module fortsym_kernel_emit
    ! Emit scalar leaves from the backend-neutral kernel IR.
    !
    ! This module is intentionally the only place where Fortran and CUDA
    ! spellings meet. The IR has no launch geometry, residency, or dialect
    ! branches. A generated CUDA leaf can therefore be called by a later
    ! backend-owned global wrapper without making fortsym know about grids or
    ! streams.
    use, intrinsic :: iso_fortran_env, only: real32, real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortsym_kernel_ir, only: kernel_ir_t, kernel_ir_node_t, IR_LITERAL, &
        IR_SYMBOL, IR_CONSTANT, IR_ADD, IR_MUL, IR_POW, IR_FUNCTION
    use fortsym_string, only: str_t, strbuf_t, str, chars
    use fortsym_expr, only: expr_t
    use fortsym_quadratic, only: quadratic_t
    use fortsym_dialect, only: dialect, DIA_FORTRAN, fn_spelling, &
        fortran_function_supported, fortran_function_arity_ok, &
        fortran_function_uses_special
    use fortsym_print, only: print_expr_in
    use fortsym_kernel_target, only: TARGET_DEFAULT_VALUE => TARGET_DEFAULT, &
        TARGET_FORTRAN_CPU_VALUE => TARGET_FORTRAN_CPU, &
        TARGET_FORTRAN_OPENMP_TARGET_VALUE => TARGET_FORTRAN_OPENMP_TARGET, &
        TARGET_FORTRAN_OPENACC_VALUE => TARGET_FORTRAN_OPENACC, &
        TARGET_DUAL_VALUE => TARGET_FORTRAN_OPENMP_TARGET_AND_OPENACC, &
        TARGET_CUDA_VALUE => TARGET_CUDA, &
        TARGET_SIMD_VALUE => TARGET_FORTRAN_OPENMP_SIMD, &
        TARGET_METAL_VALUE => TARGET_METAL, &
        target_directives, target_is_valid, target_name
    use fortsym_precision, only: PRECISION_REAL64, PRECISION_REAL32, &
        PRECISION_MIXED, precision_is_valid, precision_name
    use fortsym_names, only: valid_fortran_name, same_fortran_name, &
        map_fortran_names
    use fortsym_fortgen_adapter, only: to_fortgen_kernel_ir
    use fortgen_kernel_ir, only: fg_kernel_ir_t => kernel_ir_t
    use fortgen_kernel_emit, only: fg_kernel_emit_spec_t => kernel_emit_spec_t, &
        fg_emit_fortran_kernel_ir => emit_fortran_kernel_ir, &
        fg_emit_cuda_device_ir => emit_cuda_device_ir, &
        fg_emit_metal_device_ir => emit_metal_device_ir, &
        fg_emit_cuda_batch_ir => emit_cuda_batch_ir, &
        fg_emit_python_kernel_ir => emit_python_kernel_ir, &
        fg_emit_warp_kernel_ir => emit_warp_kernel_ir, &
        fg_emit_warp_grad_ir => emit_warp_grad_ir, &
        fg_emit_jax_kernel_ir => emit_jax_kernel_ir, &
        fg_emit_jax_grad_ir => emit_jax_grad_ir, &
        fg_emit_torch_kernel_ir => emit_torch_kernel_ir, &
        fg_emit_torch_grad_ir => emit_torch_grad_ir, &
        fg_emit_fortad_rule_ir => emit_fortad_rule_ir, &
        fg_emit_fortran_batch_ir => emit_fortran_batch_ir
    use fortgen_batch_layout, only: GROUP_INPUT, GROUP_OUTPUT
    use fortgen_tensor_emit, only: fg_tensor_spec_t => tensor_kernel_spec_t, &
        fg_tensor_fortran => emit_tensor_fortran, fg_tensor_cuda => emit_tensor_cuda
    use fortgen_layout, only: wrap_fortran_source
    use fortgen_kernel_target, only: fg_target_from_name => target_from_name
    use fortgen_precision, only: fg_precision_from_name => precision_from_name
    use fortgen_string, only: fg_str_t => str_t, fg_str => str, fg_chars => chars
    use fortgen_precision_emit, only: fg_emit_family => emit_cpu_precision_variants
    use fortsym_kernel_ir, only: lower_kernel_ir
    implicit none
    private

    public :: tensor_kernel_spec_t, emit_tensor_fortran, emit_tensor_cuda
    public :: emit_cpu_precision_kernels
    public :: kernel_emission_policy_t, kernel_emit_spec_t
    public :: emit_fortran_kernel_ir, emit_cuda_device_ir, emit_python_kernel_ir
    public :: emit_warp_kernel_ir, emit_warp_grad_ir
    public :: emit_framework_kernel_ir, emit_framework_grad_ir, emit_fortad_rule_ir
    public :: FRAMEWORK_JAX, FRAMEWORK_TORCH, FRAMEWORK_WARP
    public :: emit_metal_device_ir, emit_cuda_batch_ir
    public :: emit_fortran_batch_ir
    public :: emit_table
    public :: fortran_constant_text
    public :: TARGET_DEFAULT, TARGET_FORTRAN_CPU
    public :: TARGET_FORTRAN_OPENMP_TARGET, TARGET_FORTRAN_OPENACC
    public :: TARGET_FORTRAN_OPENMP_TARGET_AND_OPENACC, TARGET_CUDA
    public :: TARGET_FORTRAN_OPENMP_SIMD, TARGET_METAL
    public :: target_name
    public :: PRECISION_REAL64, PRECISION_REAL32, PRECISION_MIXED
    public :: precision_name

    integer, parameter :: TARGET_DEFAULT = TARGET_DEFAULT_VALUE
    integer, parameter :: FRAMEWORK_JAX = 1, FRAMEWORK_TORCH = 2, FRAMEWORK_WARP = 3
    integer, parameter :: TARGET_FORTRAN_CPU = TARGET_FORTRAN_CPU_VALUE
    integer, parameter :: TARGET_FORTRAN_OPENMP_TARGET = &
        TARGET_FORTRAN_OPENMP_TARGET_VALUE
    integer, parameter :: TARGET_FORTRAN_OPENACC = TARGET_FORTRAN_OPENACC_VALUE
    integer, parameter :: TARGET_FORTRAN_OPENMP_TARGET_AND_OPENACC = TARGET_DUAL_VALUE
    integer, parameter :: TARGET_CUDA = TARGET_CUDA_VALUE
    integer, parameter :: TARGET_FORTRAN_OPENMP_SIMD = TARGET_SIMD_VALUE
    integer, parameter :: TARGET_METAL = TARGET_METAL_VALUE

    !> Named, unconditional source-emission policies. These are structural
    !> choices made from the exact expression before a compiler sees floats;
    !> they do not rely on fast-math reassociation.
    type :: kernel_emission_policy_t
        !> Expand exact integer powers through this magnitude in scalar IR
        !> emission; negative powers multiply typed reciprocals. Zero disables
        !> expansion while retaining exact neutral-element folding.
        integer :: small_power_limit = 3
        !> Remove exact zero/one neutral elements and fold exact constant powers.
        logical :: fold_exact_constants = .true.
        !> Turn a constant reciprocal into a real literal before emission.
        logical :: eliminate_constant_divisions = .true.
        !> Inline one-use product terms in sums so compilers can form an FMA.
        logical :: shape_fma = .true.
    end type kernel_emission_policy_t

    interface emit_table
        module procedure emit_table_expr_1d
        module procedure emit_table_expr_2d
        module procedure emit_table_quadratic_1d
        module procedure emit_table_quadratic_2d
    end interface emit_table

    integer, parameter :: dp = real64
    integer, parameter :: BACKEND_FORTRAN = 1
    integer, parameter :: BACKEND_CUDA = 2

    !> Tensor schedule parameters. The caller owns basis tables and the leaf's
    !> symbolic mathematics. Cells are the leftmost SIMD index on the CPU.
    type :: tensor_kernel_spec_t
        type(str_t) :: name
        integer :: dimension = 2
        integer :: nloc = 2
        integer :: nq = 2
        integer :: batch = 8
        integer :: ncoeff = 0
        integer :: precision = PRECISION_REAL64
        logical :: cell_tables = .false.
    end type tensor_kernel_spec_t

    type :: kernel_emit_spec_t
        type(str_t) :: name
        type(str_t), allocatable :: args(:)
        type(str_t), allocatable :: outputs(:)
        type(str_t) :: temp_prefix
        !> Stable target identity. The default retains the historical
        !> undecorated IR-emitter output; explicit targets select spelling and
        !> Fortran device decoration without changing the IR.
        integer :: target = TARGET_DEFAULT
        !> Source choices applied to this kernel's lowered IR.
        type(kernel_emission_policy_t) :: policy
        !> Scalar precision. MIXED uses real32 arithmetic and a real64 output
        !> boundary, which is the accumulation path for this scalar leaf.
        integer :: precision = PRECISION_REAL64
        !! Emit the Fortran leaf as a `pure` procedure. Generated kernels only
        !! ever call intrinsics on their arguments, so purity is always sound;
        !! it is opt-in solely so existing committed kernels stay byte-identical
        !! until their consumer asks for it. Ignored by the CUDA backend, which
        !! has no such concept.
        logical :: pure_procedure = .false.
        !> Optional module supplying nonstandard special functions. An empty
        !> value selects the consumer-standard `fortnum_special` umbrella.
        type(str_t) :: special_module
        !> Batch driver only (`emit_fortran_batch_ir`): names of `args` that
        !> are uniform across the batch. They are scalars in the driver and
        !> appear in the leaf's `uniform(...)` clause.
        type(str_t), allocatable :: uniform(:)
        !> Batch driver only. When false, the driver opens no thread team. Use
        !> it when the consumer calls the driver from inside its own parallel
        !> region, where a nested one-thread team costs more than the kernel.
        logical :: batch_threaded = .true.
        type(str_t) :: generator
        type(str_t) :: generator_revision
        type(str_t) :: regenerate_command
    end type kernel_emit_spec_t

contains

    function emit_tensor_fortran(roots, leaf, tensor, ok, message) result(source)
        type(expr_t), intent(in) :: roots(:)
        type(kernel_emit_spec_t), intent(in) :: leaf
        type(tensor_kernel_spec_t), intent(in) :: tensor
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        source = emit_tensor_kernel(roots, leaf, tensor, .false., ok, message)
    end function emit_tensor_fortran

    function emit_tensor_cuda(roots, leaf, tensor, ok, message) result(source)
        type(expr_t), intent(in) :: roots(:)
        type(kernel_emit_spec_t), intent(in) :: leaf
        type(tensor_kernel_spec_t), intent(in) :: tensor
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        source = emit_tensor_kernel(roots, leaf, tensor, .true., ok, message)
    end function emit_tensor_cuda

    function emit_tensor_kernel(roots, leaf, tensor, cuda, ok, message) result(source)
        type(expr_t), intent(in) :: roots(:)
        type(kernel_emit_spec_t), intent(in) :: leaf
        type(tensor_kernel_spec_t), intent(in) :: tensor
        logical, intent(in) :: cuda
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        type(kernel_ir_t) :: ir
        type(fg_kernel_ir_t) :: fg_ir
        type(fg_kernel_emit_spec_t) :: fg_leaf
        type(fg_tensor_spec_t) :: fg_tensor
        type(fg_str_t) :: emitted
        source = str('')
        call lower_kernel_ir(roots, ir, ok, message)
        if (.not. ok) return
        call to_fortgen_kernel_ir(ir, fg_ir, ok, message)
        if (.not. ok) return
        call map_fortgen_spec(leaf, fg_leaf, ok, message)
        if (.not. ok) return
        fg_tensor%name = fg_str(chars(tensor%name))
        fg_tensor%dimension = tensor%dimension
        fg_tensor%nloc = tensor%nloc
        fg_tensor%nq = tensor%nq
        fg_tensor%batch = tensor%batch
        fg_tensor%ncoeff = tensor%ncoeff
        fg_tensor%cell_tables = tensor%cell_tables
        fg_tensor%precision = fg_precision_from_name(precision_name(tensor%precision))
        if (cuda) then
            emitted = fg_tensor_cuda(fg_ir, fg_leaf, fg_tensor, ok, message)
        else
            emitted = fg_tensor_fortran(fg_ir, fg_leaf, fg_tensor, ok, message)
        end if
        if (ok) source = str(fg_chars(emitted))
    end function emit_tensor_kernel

    function emit_cpu_precision_kernels(roots, spec, ok, message, compute) result(source)
        !! Lower the mathematical definition once; FortGen owns format emission.
        type(expr_t), intent(in) :: roots(:)
        type(kernel_emit_spec_t), intent(in) :: spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        integer, intent(in), optional :: compute
        type(str_t) :: source
        type(kernel_ir_t) :: ir
        type(fg_kernel_ir_t) :: fg_ir
        type(fg_kernel_emit_spec_t) :: fg_spec
        type(fg_str_t) :: emitted
        source = str('')
        call lower_kernel_ir(roots, ir, ok, message)
        if (.not. ok) return
        call to_fortgen_kernel_ir(ir, fg_ir, ok, message)
        if (.not. ok) return
        call map_fortgen_spec(spec, fg_spec, ok, message)
        if (.not. ok) return
        emitted = fg_emit_family(fg_ir, fg_spec, ok, message, compute)
        if (ok) source = str(fg_chars(emitted))
    end function emit_cpu_precision_kernels


    !> Emit a typed rank-one constant table. Every value goes through the same
    !> Fortran renderer used by kernel emission; comments are placed after the
    !> continuation marker so they cannot hide a required token.
    function emit_table_expr_1d(name, values, declared_kind, comments, ok, message) &
            result(source)
        character(*), intent(in) :: name, declared_kind
        type(expr_t), intent(in) :: values(:)
        character(*), intent(in), optional :: comments(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        type(strbuf_t) :: b
        integer :: k, shape1(1)

        call validate_table_header(name, declared_kind, size(values), ok, message)
        if (.not. ok) then
            source = str("")
            return
        end if
        if (present(comments)) then
            if (size(comments) /= size(values)) then
                ok = .false.
                message = "table emitter: comment count does not match table size"
                source = str("")
                return
            end if
        end if

        shape1(1) = size(values)
        call append_table_header(b, name, declared_kind, shape1)
        do k = 1, size(values)
            if (present(comments)) then
                call append_table_value(b, values(k), k == size(values), ok, &
                    message, comments(k), trailer=rank_one_trailer(k == size(values)))
            else
                call append_table_value(b, values(k), k == size(values), ok, message, &
                    trailer=rank_one_trailer(k == size(values)))
            end if
            if (.not. ok) then
                source = str("")
                return
            end if
        end do
        source = b%to_str()
    end function emit_table_expr_1d

    !> Emit a rank-two table as a Fortran RESHAPE over the same flat typed
    !> constructor. Fortran array constructors are rank one; column-major
    !> flattening therefore preserves the declared `(rows, columns)` shape.
    function emit_table_expr_2d(name, values, declared_kind, comments, ok, message) &
            result(source)
        character(*), intent(in) :: name, declared_kind
        type(expr_t), intent(in) :: values(:, :)
        character(*), intent(in), optional :: comments(:, :)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        type(strbuf_t) :: b
        integer :: i, j, flat, total, shape2(2)

        call validate_table_header(name, declared_kind, size(values), ok, message)
        if (.not. ok) then
            source = str("")
            return
        end if
        if (present(comments)) then
            if (any(shape(comments) /= shape(values))) then
                ok = .false.
                message = "table emitter: comment shape does not match table shape"
                source = str("")
                return
            end if
        end if

        total = size(values)
        shape2(1) = size(values, 1)
        shape2(2) = size(values, 2)
        call append_table_header(b, name, declared_kind, &
            shape2)
        flat = 0
        do j = 1, size(values, 2)
            do i = 1, size(values, 1)
                flat = flat + 1
                if (present(comments)) then
                    call append_table_value(b, values(i, j), flat == total, ok, &
                        message, comments(i, j), trailer=table_trailer(size(values, 1), &
                        size(values, 2), flat == total))
                else
                    call append_table_value(b, values(i, j), flat == total, ok, message, &
                        trailer=table_trailer(size(values, 1), size(values, 2), flat == total))
                end if
                if (.not. ok) then
                    source = str("")
                    return
                end if
            end do
        end do
        source = b%to_str()
    end function emit_table_expr_2d

    function emit_table_quadratic_1d(name, values, declared_kind, comments, ok, message) &
            result(source)
        character(*), intent(in) :: name, declared_kind
        type(quadratic_t), intent(in) :: values(:)
        character(*), intent(in), optional :: comments(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        type(strbuf_t) :: b
        integer :: k, shape1(1)

        call validate_table_header(name, declared_kind, size(values), ok, message)
        if (.not. ok) then
            source = str("")
            return
        end if
        if (present(comments)) then
            if (size(comments) /= size(values)) then
                ok = .false.
                message = "table emitter: comment count does not match table size"
                source = str("")
                return
            end if
        end if

        shape1(1) = size(values)
        call append_table_header(b, name, declared_kind, shape1)
        do k = 1, size(values)
            if (present(comments)) then
                call append_quadratic_value(b, values(k), k == size(values), ok, &
                    message, comments(k), trailer=rank_one_trailer(k == size(values)))
            else
                call append_quadratic_value(b, values(k), k == size(values), ok, message, &
                    trailer=rank_one_trailer(k == size(values)))
            end if
            if (.not. ok) then
                source = str("")
                return
            end if
        end do
        source = b%to_str()
    end function emit_table_quadratic_1d

    function emit_table_quadratic_2d(name, values, declared_kind, comments, ok, message) &
            result(source)
        character(*), intent(in) :: name, declared_kind
        type(quadratic_t), intent(in) :: values(:, :)
        character(*), intent(in), optional :: comments(:, :)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        type(strbuf_t) :: b
        integer :: i, j, flat, total, shape2(2)

        call validate_table_header(name, declared_kind, size(values), ok, message)
        if (.not. ok) then
            source = str("")
            return
        end if
        if (present(comments)) then
            if (any(shape(comments) /= shape(values))) then
                ok = .false.
                message = "table emitter: comment shape does not match table shape"
                source = str("")
                return
            end if
        end if

        total = size(values)
        shape2(1) = size(values, 1)
        shape2(2) = size(values, 2)
        call append_table_header(b, name, declared_kind, &
            shape2)
        flat = 0
        do j = 1, size(values, 2)
            do i = 1, size(values, 1)
                flat = flat + 1
                if (present(comments)) then
                    call append_quadratic_value(b, values(i, j), flat == total, ok, &
                        message, comments(i, j), trailer=table_trailer(size(values, 1), &
                        size(values, 2), flat == total))
                else
                    call append_quadratic_value(b, values(i, j), flat == total, ok, message, &
                        trailer=table_trailer(size(values, 1), size(values, 2), flat == total))
                end if
                if (.not. ok) then
                    source = str("")
                    return
                end if
            end do
        end do
        source = b%to_str()
    end function emit_table_quadratic_2d

    subroutine append_table_header(b, name, declared_kind, shape)
        type(strbuf_t), intent(inout) :: b
        character(*), intent(in) :: name, declared_kind
        integer, intent(in) :: shape(:)

        call b%append(declared_kind//", parameter :: "//name//"(")
        call b%append(chars(str(shape(1))))
        if (size(shape) == 2) then
            call b%append(",")
            call b%append(chars(str(shape(2))))
        end if
        if (size(shape) == 1) then
            call b%append(") = [ "//declared_kind//" :: &")
        else
            call b%append(") = reshape([ "//declared_kind//" :: &")
        end if
        call b%newline()
    end subroutine append_table_header

    subroutine validate_table_header(name, declared_kind, count, ok, message)
        character(*), intent(in) :: name, declared_kind
        integer, intent(in) :: count
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message

        ok = .false.
        message = ""
        if (.not. valid_fortran_name(name)) then
            message = "table emitter: table name is invalid"
            return
        end if
        if (len_trim(declared_kind) == 0) then
            message = "table emitter: declared kind is empty"
            return
        end if
        if (count == 0) then
            message = "table emitter: table is empty"
            return
        end if
        ok = .true.
    end subroutine validate_table_header

    subroutine append_table_value(b, value, last, ok, message, comment, trailer)
        type(strbuf_t), intent(inout) :: b
        type(expr_t), intent(in) :: value
        logical, intent(in) :: last
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        character(*), intent(in), optional :: comment
        character(*), intent(in), optional :: trailer
        type(str_t) :: rendered

        rendered = print_expr_in(value, dialect(DIA_FORTRAN), ok)
        if (.not. ok) then
            message = "table emitter: value is not Fortran-representable"
            return
        end if
        call append_table_text(b, chars(rendered), last, comment, trailer)
        message = ""
    end subroutine append_table_value

    subroutine append_quadratic_value(b, value, last, ok, message, comment, trailer)
        type(strbuf_t), intent(inout) :: b
        type(quadratic_t), intent(in) :: value
        logical, intent(in) :: last
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        character(*), intent(in), optional :: comment
        character(*), intent(in), optional :: trailer

        ok = value%radicand > 1
        if (.not. ok) then
            message = "table emitter: quadratic radicand is invalid"
            return
        end if
        call append_table_text(b, quadratic_fortran_text(value), last, comment, trailer)
        message = ""
    end subroutine append_quadratic_value

    subroutine append_table_text(b, rendered, last, comment, trailer)
        type(strbuf_t), intent(inout) :: b
        character(*), intent(in) :: rendered
        logical, intent(in) :: last
        character(*), intent(in), optional :: comment
        character(*), intent(in), optional :: trailer

        call b%append("    ")
        call b%append(rendered)
        if (last .and. present(trailer)) call b%append(trailer)
        if (.not. last) call b%append(", &")
        if (present(comment)) then
            if (len_trim(comment) > 0) then
                call b%append("  ! ")
                call b%append(trim(comment))
            end if
        end if
        call b%newline()
    end subroutine append_table_text

    function quadratic_fortran_text(value) result(text)
        type(quadratic_t), intent(in) :: value
        character(:), allocatable :: text
        character(:), allocatable :: a, b, root, d

        a = rational_fortran_text(chars(value%a))
        b = rational_fortran_text(chars(value%b))
        d = integer_fortran_text(value%radicand)
        root = "sqrt("//d//")"
        if (b == "0.0d0") then
            text = a
        else if (a == "0.0d0") then
            text = b//"*"//root
        else
            text = a//" + ("//b//")*"//root
        end if
    end function quadratic_fortran_text

    function rational_fortran_text(value) result(text)
        character(*), intent(in) :: value
        character(:), allocatable :: text
        integer :: slash

        slash = index(value, "/")
        if (slash == 0) then
            text = trim(value)//".0d0"
        else
            text = trim(value(:slash - 1))//".0d0/"//trim(value(slash + 1:))//".0d0"
        end if
    end function rational_fortran_text

    function integer_fortran_text(value) result(text)
        integer, intent(in) :: value
        character(:), allocatable :: text
        character(32) :: buffer

        write (buffer, "(i0)") value
        text = trim(buffer)//".0d0"
    end function integer_fortran_text

    function rank_one_trailer(last) result(text)
        logical, intent(in) :: last
        character(:), allocatable :: text

        text = ""
        if (last) text = " ]"
    end function rank_one_trailer

    function table_trailer(rows, columns, last) result(text)
        integer, intent(in) :: rows, columns
        logical, intent(in) :: last
        character(:), allocatable :: text

        text = ""
        if (last) then
            text = "], ["//chars(str(rows))//", "//chars(str(columns))//"]"
            text = text//")"
        end if
    end function table_trailer

    subroutine map_fortgen_spec(spec, fg_spec, ok, message)
        type(kernel_emit_spec_t), intent(in) :: spec
        type(fg_kernel_emit_spec_t), intent(out) :: fg_spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        integer :: k

        ok = .false.
        message = ""
        if (.not. allocated(spec%args)) then
            message = "kernel emitter: argument names are not allocated"
            return
        end if
        if (.not. allocated(spec%outputs)) then
            message = "kernel emitter: output names are not allocated"
            return
        end if

        fg_spec%name = fg_str(chars(spec%name))
        allocate(fg_spec%args(size(spec%args)))
        allocate(fg_spec%outputs(size(spec%outputs)))
        do k = 1, size(spec%args)
            fg_spec%args(k) = fg_str(chars(spec%args(k)))
        end do
        do k = 1, size(spec%outputs)
            fg_spec%outputs(k) = fg_str(chars(spec%outputs(k)))
        end do
        fg_spec%temp_prefix = fg_str(chars(spec%temp_prefix))
        if (spec%target == TARGET_FORTRAN_OPENMP_SIMD) then
            ! The body is the CPU leaf; the declare-simd line is added by
            ! emit_fortran_kernel_ir after FortGen has produced it.
            fg_spec%target = fg_target_from_name(target_name(TARGET_FORTRAN_CPU))
        else
            fg_spec%target = fg_target_from_name(target_name(spec%target))
        end if
        fg_spec%precision = fg_precision_from_name(precision_name(spec%precision))
        if (fg_spec%target == -999 .or. fg_spec%precision == 0) then
            message = "kernel emitter: FortGen target/precision mapping failed"
            return
        end if
        fg_spec%policy%small_power_limit = spec%policy%small_power_limit
        fg_spec%policy%fold_exact_constants = spec%policy%fold_exact_constants
        fg_spec%policy%eliminate_constant_divisions = &
            spec%policy%eliminate_constant_divisions
        fg_spec%policy%shape_fma = spec%policy%shape_fma
        fg_spec%pure_procedure = spec%pure_procedure
        fg_spec%special_module = fg_str(chars(spec%special_module))
        fg_spec%producer = fg_str("fortsym")
        fg_spec%generator = fg_str(chars(spec%generator))
        fg_spec%generator_revision = fg_str(chars(spec%generator_revision))
        fg_spec%regenerate_command = fg_str(chars(spec%regenerate_command))
        ok = .true.
    end subroutine map_fortgen_spec

    function emit_fortran_kernel_ir(ir, spec, ok, message) result(source)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        type(fg_kernel_ir_t) :: fg_ir
        type(fg_kernel_emit_spec_t) :: fg_spec
        type(fg_str_t) :: fg_source

        call to_fortgen_kernel_ir(ir, fg_ir, ok, message)
        if (.not. ok) then
            source = str("")
            return
        end if
        call map_fortgen_spec(spec, fg_spec, ok, message)
        if (.not. ok) then
            source = str("")
            return
        end if
        fg_source = fg_emit_fortran_kernel_ir(fg_ir, fg_spec, ok, message)
        if (.not. ok) then
            source = str("")
            return
        end if
        source = str(fg_chars(fg_source))
        if (spec%target == TARGET_FORTRAN_OPENMP_SIMD) then
            source = str(wrap_fortran_source( &
                add_declare_simd(fg_chars(fg_source), spec, ok, message)))
            if (.not. ok) source = str("")
        end if
    end function emit_fortran_kernel_ir

    !> Emit a Python function through FortGen. The spec target must be
    !> TARGET_DEFAULT; the imaginary unit is emitted as `1j`.
    function emit_python_kernel_ir(ir, spec, ok, message) result(source)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        type(fg_kernel_ir_t) :: fg_ir
        type(fg_kernel_emit_spec_t) :: fg_spec
        type(fg_str_t) :: fg_source

        source = str("")
        call to_fortgen_kernel_ir(ir, fg_ir, ok, message)
        if (.not. ok) return
        call map_fortgen_spec(spec, fg_spec, ok, message)
        if (.not. ok) return
        fg_source = fg_emit_python_kernel_ir(fg_ir, fg_spec, ok, message)
        if (.not. ok) return
        source = str(fg_chars(fg_source))
    end function emit_python_kernel_ir

    !> NVIDIA Warp `@wp.func` of the kernel through FortGen.
    function emit_warp_kernel_ir(ir, spec, ok, message) result(source)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        type(fg_kernel_ir_t) :: fg_ir
        type(fg_kernel_emit_spec_t) :: fg_spec
        type(fg_str_t) :: fg_source

        source = str("")
        call to_fortgen_kernel_ir(ir, fg_ir, ok, message)
        if (.not. ok) return
        call map_fortgen_spec(spec, fg_spec, ok, message)
        if (.not. ok) return
        fg_source = fg_emit_warp_kernel_ir(fg_ir, fg_spec, ok, message)
        if (.not. ok) return
        source = str(fg_chars(fg_source))
    end function emit_warp_kernel_ir

    !> The kernel as JAX, PyTorch or Warp source through FortGen.
    function emit_framework_kernel_ir(ir, spec, framework, ok, message) result(source)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        integer, intent(in) :: framework
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        type(fg_kernel_ir_t) :: fg_ir
        type(fg_kernel_emit_spec_t) :: fg_spec
        type(fg_str_t) :: fg_source

        source = str("")
        call to_fortgen_kernel_ir(ir, fg_ir, ok, message)
        if (.not. ok) return
        call map_fortgen_spec(spec, fg_spec, ok, message)
        if (.not. ok) return
        select case (framework)
        case (FRAMEWORK_JAX)
            fg_source = fg_emit_jax_kernel_ir(fg_ir, fg_spec, ok, message)
        case (FRAMEWORK_TORCH)
            fg_source = fg_emit_torch_kernel_ir(fg_ir, fg_spec, ok, message)
        case default
            fg_source = fg_emit_warp_kernel_ir(fg_ir, fg_spec, ok, message)
        end select
        if (.not. ok) return
        source = str(fg_chars(fg_source))
    end function emit_framework_kernel_ir

    !> The kernel with the framework's custom gradient built from `vjp_ir`:
    !> `jax.custom_vjp`, `torch.autograd.Function` or `@wp.func_grad`.
    function emit_framework_grad_ir(ir, spec, vjp_ir, vjp_spec, framework, ok, message) &
        result(source)
        type(kernel_ir_t), intent(in) :: ir, vjp_ir
        type(kernel_emit_spec_t), intent(in) :: spec, vjp_spec
        integer, intent(in) :: framework
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        type(fg_kernel_ir_t) :: fg_ir, fg_vjp_ir
        type(fg_kernel_emit_spec_t) :: fg_spec, fg_vjp_spec
        type(fg_str_t) :: fg_source

        source = str("")
        call to_fortgen_kernel_ir(ir, fg_ir, ok, message)
        if (.not. ok) return
        call to_fortgen_kernel_ir(vjp_ir, fg_vjp_ir, ok, message)
        if (.not. ok) return
        call map_fortgen_spec(spec, fg_spec, ok, message)
        if (.not. ok) return
        call map_fortgen_spec(vjp_spec, fg_vjp_spec, ok, message)
        if (.not. ok) return
        select case (framework)
        case (FRAMEWORK_JAX)
            fg_source = fg_emit_jax_grad_ir(fg_ir, fg_spec, fg_vjp_ir, fg_vjp_spec, ok, message)
        case (FRAMEWORK_TORCH)
            fg_source = fg_emit_torch_grad_ir(fg_ir, fg_spec, fg_vjp_ir, fg_vjp_spec, ok, &
                message)
        case default
            fg_source = fg_emit_warp_grad_ir(fg_ir, fg_spec, fg_vjp_ir, fg_vjp_spec, ok, &
                message)
        end select
        if (.not. ok) return
        source = str(fg_chars(fg_source))
    end function emit_framework_grad_ir

    !> Fortran tangent and adjoint routines of the kernel with the fortad call
    !> rule in the header, from the forward and reverse derivative kernels.
    function emit_fortad_rule_ir(ir, spec, jvp_ir, jvp_spec, vjp_ir, vjp_spec, ok, &
        message) result(source)
        type(kernel_ir_t), intent(in) :: ir, jvp_ir, vjp_ir
        type(kernel_emit_spec_t), intent(in) :: spec, jvp_spec, vjp_spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        type(fg_kernel_ir_t) :: fg_ir, fg_jvp_ir, fg_vjp_ir
        type(fg_kernel_emit_spec_t) :: fg_spec, fg_jvp_spec, fg_vjp_spec
        type(fg_str_t) :: fg_source

        source = str("")
        call to_fortgen_kernel_ir(ir, fg_ir, ok, message)
        if (ok) call to_fortgen_kernel_ir(jvp_ir, fg_jvp_ir, ok, message)
        if (ok) call to_fortgen_kernel_ir(vjp_ir, fg_vjp_ir, ok, message)
        if (ok) call map_fortgen_spec(spec, fg_spec, ok, message)
        if (ok) call map_fortgen_spec(jvp_spec, fg_jvp_spec, ok, message)
        if (ok) call map_fortgen_spec(vjp_spec, fg_vjp_spec, ok, message)
        if (.not. ok) return
        fg_source = fg_emit_fortad_rule_ir(fg_ir, fg_spec, fg_jvp_ir, fg_jvp_spec, &
            fg_vjp_ir, fg_vjp_spec, ok, message)
        if (.not. ok) return
        source = str(fg_chars(fg_source))
    end function emit_fortad_rule_ir

    !> The Warp `@wp.func` of `ir` and its `@wp.func_grad` from `vjp_ir`, the
    !> reverse derivative, through FortGen.
    function emit_warp_grad_ir(ir, spec, vjp_ir, vjp_spec, ok, message) result(source)
        type(kernel_ir_t), intent(in) :: ir, vjp_ir
        type(kernel_emit_spec_t), intent(in) :: spec, vjp_spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        type(fg_kernel_ir_t) :: fg_ir, fg_vjp_ir
        type(fg_kernel_emit_spec_t) :: fg_spec, fg_vjp_spec
        type(fg_str_t) :: fg_source

        source = str("")
        call to_fortgen_kernel_ir(ir, fg_ir, ok, message)
        if (.not. ok) return
        call to_fortgen_kernel_ir(vjp_ir, fg_vjp_ir, ok, message)
        if (.not. ok) return
        call map_fortgen_spec(spec, fg_spec, ok, message)
        if (.not. ok) return
        call map_fortgen_spec(vjp_spec, fg_vjp_spec, ok, message)
        if (.not. ok) return
        fg_source = fg_emit_warp_grad_ir(fg_ir, fg_spec, fg_vjp_ir, fg_vjp_spec, ok, &
            message)
        if (.not. ok) return
        source = str(fg_chars(fg_source))
    end function emit_warp_grad_ir

    !> Insert `!$omp declare simd [uniform(...)]` as the first line of
    !> the leaf's specification part, directly after its subroutine statement.
    function add_declare_simd(source, spec, ok, message) result(text)
        character(*), intent(in) :: source
        type(kernel_emit_spec_t), intent(in) :: spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        character(:), allocatable :: text, header, directive
        integer :: pos, eol, k, j
        logical :: found

        ok = .false.
        message = ""
        text = source
        ! The nameless form applies to the enclosing procedure; the named form
        ! is rejected by older gfortran inside a module procedure.
        directive = "    !$omp declare simd"
        if (allocated(spec%uniform)) then
            if (size(spec%uniform) > 0) then
                directive = directive // " uniform("
                do k = 1, size(spec%uniform)
                    found = .false.
                    do j = 1, size(spec%args)
                        if (same_fortran_name(chars(spec%uniform(k)), &
                            chars(spec%args(j)))) found = .true.
                    end do
                    if (.not. found) then
                        message = "kernel emitter: uniform name is not an argument: " &
                            // chars(spec%uniform(k))
                        return
                    end if
                    if (k > 1) directive = directive // ", "
                    directive = directive // chars(spec%uniform(k))
                end do
                directive = directive // ")"
            end if
        end if
        text = insert_after_header(source, chars(spec%name), directive, ok, message)
    end function add_declare_simd

    !> Insert one directive line as the first line of a leaf's specification
    !> part, directly after its (optionally pure) subroutine statement.
    function insert_after_header(source, name, directive, ok, message) result(text)
        character(*), intent(in) :: source, name, directive
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        character(:), allocatable :: text, header
        integer :: pos, eol

        ok = .false.
        message = ""
        text = source
        header = "subroutine " // name // "("
        pos = index(source, new_line("a") // header)
        if (pos > 0) then
            pos = pos + 1
        else if (index(source, header) == 1) then
            pos = 1
        else
            pos = index(source, new_line("a") // "pure " // header)
            if (pos == 0) then
                message = "kernel emitter: leaf header not found for declare simd"
                return
            end if
            pos = pos + 1
        end if
        eol = index(source(pos:), new_line("a"))
        if (eol == 0) then
            message = "kernel emitter: leaf header is not terminated"
            return
        end if
        eol = pos + eol - 1
        ! A long header is continued over several lines; the directive goes
        ! after the whole statement.
        do while (statement_continues(source(pos:eol - 1)))
            pos = eol + 1
            eol = index(source(pos:), new_line("a"))
            if (eol == 0) then
                message = "kernel emitter: leaf header is not terminated"
                return
            end if
            eol = pos + eol - 1
        end do
        text = source(1:eol) // directive // new_line("a") // source(eol + 1:)
        ok = .true.
    end function insert_after_header

    !> True when a free-form source line ends with a continuation ampersand.
    pure function statement_continues(line) result(continues)
        character(*), intent(in) :: line
        logical :: continues
        integer :: last

        last = len_trim(line)
        continues = .false.
        if (last > 0) continues = line(last:last) == "&"
    end function statement_continues

    !> Emit a Fortran module `<name>_batch_mod` with the batch kernel
    !> `<name>_batch(batch_n, varying args..., outputs..., uniforms...)` from
    !> FortGen's batch emitter. Varying arguments and outputs are rank-one
    !> arrays of extent batch_n; names in `spec%uniform` are scalars and come
    !> last. The loop over the points evaluates the kernel body in place, so
    !> no call is left in it for the compiler to inline.
    function emit_fortran_batch_ir(ir, spec, ok, message) result(source)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        type(fg_kernel_ir_t) :: fg_ir
        type(fg_kernel_emit_spec_t) :: fg_spec
        type(fg_str_t) :: fg_source
        type(strbuf_t) :: b
        character(:), allocatable :: name, text
        integer :: k, g, n_varying, first, last

        source = str("")
        ok = .false.
        message = ""
        if (.not. allocated(spec%args) .or. .not. allocated(spec%outputs)) then
            message = "kernel emitter: argument or output names are not allocated"
            return
        end if
        name = chars(spec%name)
        if (len(name) + 10 > 63) then
            message = "kernel emitter: kernel name is too long for the batch module"
            return
        end if
        if (spec%target /= TARGET_DEFAULT .and. spec%target /= TARGET_FORTRAN_CPU &
            .and. spec%target /= TARGET_FORTRAN_OPENMP_SIMD) then
            message = "kernel emitter: batch driver needs a host Fortran target"
            return
        end if
        if (allocated(spec%uniform)) then
            do k = 1, size(spec%uniform)
                if (.not. any([(same_fortran_name(chars(spec%uniform(k)), &
                    chars(spec%args(g))), g = 1, size(spec%args))])) then
                    message = "kernel emitter: uniform name is not an argument: "// &
                        chars(spec%uniform(k))
                    return
                end if
            end do
        end if
        call to_fortgen_kernel_ir(ir, fg_ir, ok, message)
        if (.not. ok) return
        call map_fortgen_spec(spec, fg_spec, ok, message)
        if (.not. ok) return
        ok = .false.
        fg_spec%target = TARGET_FORTRAN_CPU
        fg_spec%batch_threaded = spec%batch_threaded
        n_varying = 0
        do k = 1, size(spec%args)
            if (.not. is_uniform_name(spec, chars(spec%args(k)))) n_varying = n_varying + 1
        end do
        ! One rank-one group per varying argument and per output, named as it.
        allocate (fg_spec%layout%names(n_varying + size(spec%outputs)))
        allocate (fg_spec%layout%roles(size(fg_spec%layout%names)), &
            fg_spec%layout%widths(size(fg_spec%layout%names)))
        allocate (fg_spec%layout%arg_group(size(spec%args)), &
            fg_spec%layout%arg_column(size(spec%args)), &
            fg_spec%layout%output_group(size(spec%outputs)), &
            fg_spec%layout%output_column(size(spec%outputs)))
        fg_spec%layout%widths = 0
        fg_spec%layout%arg_group = 0
        fg_spec%layout%arg_column = 1
        fg_spec%layout%output_column = 1
        g = 0
        do k = 1, size(spec%args)
            if (is_uniform_name(spec, chars(spec%args(k)))) cycle
            g = g + 1
            fg_spec%layout%names(g) = fg_str(chars(spec%args(k)))
            fg_spec%layout%roles(g) = GROUP_INPUT
            fg_spec%layout%arg_group(k) = g
        end do
        do k = 1, size(spec%outputs)
            g = g + 1
            fg_spec%layout%names(g) = fg_str(chars(spec%outputs(k)))
            fg_spec%layout%roles(g) = GROUP_OUTPUT
            fg_spec%layout%output_group(k) = g
        end do
        fg_source = fg_emit_fortran_batch_ir(fg_ir, fg_spec, ok, message)
        if (.not. ok) return

        text = fg_chars(fg_source)
        call b%append("module "//name//"_batch_mod")
        call b%newline()
        call b%append("    implicit none")
        call b%newline()
        call b%append("    private")
        call b%newline()
        call b%append("    public :: "//name//"_batch")
        call b%newline()
        call b%append("contains")
        call b%newline()
        call b%newline()
        first = 1
        do while (first <= len(text))
            last = index(text(first:), new_line("a"))
            if (last == 0) last = len(text) - first + 2
            if (last > 1) call b%append("    "//text(first:first + last - 2))
            call b%newline()
            first = first + last
        end do
        call b%append("end module "//name//"_batch_mod")
        call b%newline()
        source = str(wrap_fortran_source(chars(b%to_str())))
    end function emit_fortran_batch_ir

    logical function is_uniform_name(spec, arg) result(found)
        type(kernel_emit_spec_t), intent(in) :: spec
        character(*), intent(in) :: arg
        integer :: k

        found = .false.
        if (.not. allocated(spec%uniform)) return
        do k = 1, size(spec%uniform)
            if (same_fortran_name(chars(spec%uniform(k)), arg)) found = .true.
        end do
    end function is_uniform_name

    function emit_cuda_device_ir(ir, spec, ok, message) result(source)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        type(fg_kernel_ir_t) :: fg_ir
        type(fg_kernel_emit_spec_t) :: fg_spec
        type(fg_str_t) :: fg_source

        call to_fortgen_kernel_ir(ir, fg_ir, ok, message)
        if (.not. ok) then
            source = str("")
            return
        end if
        call map_fortgen_spec(spec, fg_spec, ok, message)
        if (.not. ok) then
            source = str("")
            return
        end if
        fg_source = fg_emit_cuda_device_ir(fg_ir, fg_spec, ok, message)
        if (.not. ok) then
            source = str("")
            return
        end if
        source = str(fg_chars(fg_source))
    end function emit_cuda_device_ir

    function emit_metal_device_ir(ir, spec, ok, message) result(source)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        type(fg_kernel_ir_t) :: fg_ir
        type(fg_kernel_emit_spec_t) :: fg_spec
        type(fg_str_t) :: fg_source

        call to_fortgen_kernel_ir(ir, fg_ir, ok, message)
        if (.not. ok) then
            source = str("")
            return
        end if
        call map_fortgen_spec(spec, fg_spec, ok, message)
        if (.not. ok) then
            source = str("")
            return
        end if
        fg_source = fg_emit_metal_device_ir(fg_ir, fg_spec, ok, message)
        if (.not. ok) then
            source = str("")
            return
        end if
        source = str(fg_chars(fg_source))
    end function emit_metal_device_ir

    function emit_cuda_batch_ir(ir, spec, ok, message) result(source)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        type(fg_kernel_ir_t) :: fg_ir
        type(fg_kernel_emit_spec_t) :: fg_spec
        type(fg_str_t) :: fg_source

        call to_fortgen_kernel_ir(ir, fg_ir, ok, message)
        if (.not. ok) then
            source = str("")
            return
        end if
        call map_fortgen_spec(spec, fg_spec, ok, message)
        if (.not. ok) then
            source = str("")
            return
        end if
        fg_source = fg_emit_cuda_batch_ir(fg_ir, fg_spec, ok, message)
        if (.not. ok) then
            source = str("")
            return
        end if
        source = str(fg_chars(fg_source))
    end function emit_cuda_batch_ir

    subroutine prepare_fortran_ir(ir, spec, mapped_ir, mapped_spec, original_names, &
            emitted_names, changed_names, ok, message)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        type(kernel_ir_t), intent(out) :: mapped_ir
        type(kernel_emit_spec_t), intent(out) :: mapped_spec
        type(str_t), allocatable, intent(out) :: original_names(:), emitted_names(:)
        logical, allocatable, intent(out) :: changed_names(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message

        integer :: k, j, n_args, n_outputs
        logical :: map_ok, found
        character(:), allocatable :: symbol_name

        ok = .false.
        message = ""
        mapped_ir = ir
        mapped_spec = spec
        if (.not. allocated(spec%args)) then
            message = "kernel emitter: argument names are not allocated"
            return
        end if
        if (.not. allocated(spec%outputs)) then
            message = "kernel emitter: output names are not allocated"
            return
        end if
        n_args = size(spec%args)
        n_outputs = size(spec%outputs)
        allocate (original_names(n_args + n_outputs))
        allocate (emitted_names(n_args + n_outputs))
        original_names(1:n_args) = spec%args
        if (n_outputs > 0) original_names(n_args + 1:) = spec%outputs
        do k = 1, size(original_names)
            original_names(k) = str(trim(chars(original_names(k))))
        end do
        call map_fortran_names(original_names, emitted_names, changed_names, &
            map_ok, message)
        if (.not. map_ok) return
        mapped_spec%args = emitted_names(1:n_args)
        if (n_outputs > 0) mapped_spec%outputs = emitted_names(n_args + 1:)

        do k = 1, ir%n_nodes
            if (ir%nodes(k)%operation /= IR_SYMBOL) cycle
            symbol_name = chars(ir%nodes(k)%name)
            found = .false.
            do j = 1, n_args
                if (symbol_name /= trim(chars(spec%args(j)))) cycle
                mapped_ir%nodes(k)%name = emitted_names(j)
                found = .true.
                exit
            end do
            if (.not. found) then
                do j = 1, n_args
                    if (.not. same_fortran_name(symbol_name, &
                        trim(chars(spec%args(j))))) cycle
                    mapped_ir%nodes(k)%name = emitted_names(j)
                    found = .true.
                    exit
                end do
            end if
            if (.not. found .and. .not. valid_fortran_name(symbol_name)) then
                message = "kernel emitter: symbol name is not a valid Fortran identifier: "// &
                    symbol_name
                return
            end if
        end do
        ok = .true.
    end subroutine prepare_fortran_ir

    !> Apply source-level policies to a validated, topological IR. The rewrite
    !> keeps one output node for every input node (or aliases it to a child),
    !> so provenance remains easy to inspect while neutral constants disappear
    !> before declarations and assignments are emitted.
    subroutine apply_emission_policy(input, policy, output, ok, message)
        type(kernel_ir_t), intent(in) :: input
        type(kernel_emission_policy_t), intent(in) :: policy
        type(kernel_ir_t), intent(out) :: output
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message

        integer, allocatable :: mapping(:), children(:)
        integer :: i, k, node_count, operand_count
        integer :: base, exponent, exponent_value
        integer :: empty_operands(0), pow_operands(2)
        real(dp) :: value
        logical :: folded

        call output%clear()
        ok = .false.
        message = ""
        if (policy%small_power_limit < 0) then
            message = "kernel emitter: small power limit is negative"
            return
        end if
        if (.not. allocated(input%nodes) .or. .not. allocated(input%operands) .or. &
            .not. allocated(input%outputs)) then
            message = "kernel emitter: IR storage is not allocated"
            return
        end if

        allocate (mapping(input%n_nodes), source=0)
        allocate (output%nodes(input%n_nodes))
        allocate (output%operands(input%n_operands))
        allocate (output%outputs(size(input%outputs)))
        node_count = 0
        operand_count = 0

        do i = 1, input%n_nodes
            select case (input%nodes(i)%operation)
            case (IR_LITERAL, IR_SYMBOL, IR_CONSTANT)
                call append_node(output, input%nodes(i)%operation, &
                    empty_operands, input%nodes(i)%value, &
                    input%nodes(i)%name, node_count, operand_count)
                mapping(i) = node_count
            case (IR_FUNCTION)
                allocate (children(input%nodes(i)%n_operands))
                do k = 1, size(children)
                    children(k) = mapping(input%operands( &
                        input%nodes(i)%first_operand + k - 1))
                end do
                call append_node(output, IR_FUNCTION, children, &
                    input%nodes(i)%value, input%nodes(i)%name, node_count, &
                    operand_count)
                mapping(i) = node_count
                deallocate (children)
            case (IR_ADD, IR_MUL)
                allocate (children(input%nodes(i)%n_operands))
                do k = 1, size(children)
                    children(k) = mapping(input%operands( &
                        input%nodes(i)%first_operand + k - 1))
                end do
                call fold_reduction(output, input%nodes(i)%operation, children, &
                    policy%fold_exact_constants, node_count, operand_count, &
                    mapping(i), folded)
                deallocate (children)
            case (IR_POW)
                base = mapping(input%operands(input%nodes(i)%first_operand))
                exponent = mapping(input%operands( &
                    input%nodes(i)%first_operand + 1))
                folded = .false.
                if (policy%fold_exact_constants) then
                    if (literal_equals(output, exponent, 1.0_dp)) then
                        mapping(i) = base
                        folded = .true.
                    else if (literal_equals(output, exponent, 0.0_dp) .and. &
                            .not. literal_equals(output, base, 0.0_dp)) then
                        call append_literal(output, 1.0_dp, node_count, &
                            operand_count, mapping(i))
                        folded = .true.
                    else if (literal_equals(output, base, 1.0_dp)) then
                        call append_literal(output, 1.0_dp, node_count, &
                            operand_count, mapping(i))
                        folded = .true.
                    else if (literal_equals(output, base, 0.0_dp) .and. &
                            literal_integer(output, exponent, exponent_value) .and. &
                            exponent_value > 0) then
                        call append_literal(output, 0.0_dp, node_count, &
                            operand_count, mapping(i))
                        folded = .true.
                    end if
                end if
                if (.not. folded .and. policy%eliminate_constant_divisions .and. &
                    literal_integer(output, exponent, exponent_value) .and. &
                    exponent_value == -1 .and. &
                    literal_value(output, base, value) .and. value /= 0.0_dp) then
                    call append_literal(output, 1.0_dp/value, node_count, &
                        operand_count, mapping(i))
                    folded = .true.
                end if
                if (.not. folded) then
                    pow_operands(1) = base
                    pow_operands(2) = exponent
                    call append_node(output, IR_POW, pow_operands, 0.0_dp, &
                        str(""), node_count, operand_count)
                    mapping(i) = node_count
                end if
            case default
                message = "kernel emitter: policy saw unknown IR operation"
                return
            end select
        end do

        do i = 1, size(input%outputs)
            output%outputs(i) = mapping(input%outputs(i))
        end do
        output%n_nodes = node_count
        output%n_operands = operand_count
        call trim_ir_storage(output)
        ok = .true.
    end subroutine apply_emission_policy

    subroutine append_node(ir, operation, operands, value, name, node_count, &
            operand_count)
        type(kernel_ir_t), intent(inout) :: ir
        integer, intent(in) :: operation, operands(:)
        real(dp), intent(in) :: value
        type(str_t), intent(in) :: name
        integer, intent(inout) :: node_count, operand_count

        node_count = node_count + 1
        ir%nodes(node_count)%operation = operation
        ir%nodes(node_count)%value = value
        ir%nodes(node_count)%name = name
        ir%nodes(node_count)%first_operand = operand_count + 1
        ir%nodes(node_count)%n_operands = size(operands)
        if (size(operands) > 0) then
            ir%operands(operand_count + 1:operand_count + size(operands)) = operands
            operand_count = operand_count + size(operands)
        end if
    end subroutine append_node

    subroutine append_literal(ir, value, node_count, operand_count, index)
        type(kernel_ir_t), intent(inout) :: ir
        real(dp), intent(in) :: value
        integer, intent(inout) :: node_count, operand_count
        integer, intent(out) :: index
        integer :: empty_operands(0)

        call append_node(ir, IR_LITERAL, empty_operands, value, str(""), &
            node_count, operand_count)
        index = node_count
    end subroutine append_literal

    subroutine fold_reduction(ir, operation, children, enabled, node_count, &
            operand_count, index, folded)
        type(kernel_ir_t), intent(inout) :: ir
        integer, intent(in) :: operation, children(:)
        logical, intent(in) :: enabled
        integer, intent(inout) :: node_count, operand_count
        integer, intent(out) :: index
        logical, intent(out) :: folded

        integer, allocatable :: retained(:)
        integer :: k, nretained
        real(dp) :: value

        folded = .false.
        nretained = 0
        allocate (retained(size(children)))
        if (enabled) then
            if (operation == IR_MUL) then
                do k = 1, size(children)
                    if (literal_equals(ir, children(k), 0.0_dp)) then
                        call append_literal(ir, 0.0_dp, node_count, &
                            operand_count, index)
                        deallocate (retained)
                        folded = .true.
                        return
                    end if
                end do
            end if
            do k = 1, size(children)
                if (operation == IR_ADD .and. literal_equals(ir, children(k), &
                    0.0_dp)) cycle
                if (operation == IR_MUL .and. literal_equals(ir, children(k), &
                    1.0_dp)) cycle
                nretained = nretained + 1
                retained(nretained) = children(k)
            end do
        else
            retained = children
            nretained = size(children)
        end if

        if (nretained == 0) then
            value = 0.0_dp
            if (operation == IR_MUL) value = 1.0_dp
            call append_literal(ir, value, node_count, operand_count, index)
            folded = .true.
        else if (nretained == 1) then
            index = retained(1)
            folded = .true.
        else if (nretained < size(children)) then
            call append_node(ir, operation, retained(1:nretained), 0.0_dp, &
                str(""), node_count, operand_count)
            index = node_count
            folded = .true.
        else
            call append_node(ir, operation, children, 0.0_dp, str(""), &
                node_count, operand_count)
            index = node_count
        end if
        deallocate (retained)
    end subroutine fold_reduction

    logical function literal_value(ir, index, value)
        type(kernel_ir_t), intent(in) :: ir
        integer, intent(in) :: index
        real(dp), intent(out) :: value

        value = 0.0_dp
        literal_value = index >= 1 .and. index <= size(ir%nodes)
        if (.not. literal_value) then
            value = 0.0_dp
            return
        end if
        literal_value = ir%nodes(index)%operation == IR_LITERAL
        if (literal_value) value = ir%nodes(index)%value
    end function literal_value

    logical function literal_equals(ir, index, expected)
        type(kernel_ir_t), intent(in) :: ir
        integer, intent(in) :: index
        real(dp), intent(in) :: expected
        real(dp) :: value

        literal_equals = literal_value(ir, index, value) .and. value == expected
    end function literal_equals

    logical function literal_integer(ir, index, value)
        type(kernel_ir_t), intent(in) :: ir
        integer, intent(in) :: index
        integer, intent(out) :: value
        real(dp) :: real_value

        literal_integer = literal_value(ir, index, real_value)
        if (.not. literal_integer) then
            value = 0
            return
        end if
        value = nint(real_value)
        literal_integer = real(value, dp) == real_value
    end function literal_integer

    subroutine trim_ir_storage(ir)
        type(kernel_ir_t), intent(inout) :: ir
        type(kernel_ir_node_t), allocatable :: nodes(:)
        integer, allocatable :: operands(:)

        allocate (nodes(ir%n_nodes))
        if (ir%n_nodes > 0) nodes = ir%nodes(1:ir%n_nodes)
        allocate (operands(ir%n_operands))
        if (ir%n_operands > 0) operands = ir%operands(1:ir%n_operands)
        call move_alloc(nodes, ir%nodes)
        call move_alloc(operands, ir%operands)
    end subroutine trim_ir_storage

    function emit_source(ir, spec, backend, original_names, emitted_names, &
            changed_names) result(source)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        integer, intent(in) :: backend
        type(str_t), intent(in), optional :: original_names(:), emitted_names(:)
        logical, intent(in), optional :: changed_names(:)
        type(str_t) :: source
        type(strbuf_t) :: b
        character(:), allocatable :: prefix, rhs
        logical :: ok, emit_openmp, emit_openacc
        logical, allocatable :: skip_nodes(:)
        integer, allocatable :: use_counts(:)
        character(:), allocatable :: message
        integer :: k

        call target_directives(spec%target, .false., .false., emit_openmp, &
            emit_openacc)
        call count_ir_uses(ir, use_counts)
        call mark_fma_children(ir, spec%policy, use_counts, skip_nodes)

        prefix = chars(spec%temp_prefix)
        if (len(prefix) == 0) prefix = "t"

        if (backend == BACKEND_FORTRAN) then
            call b%append("! Generated by fortsym. Do not edit.")
            call b%newline()
            call append_provenance(b, spec, "!")
            call append_name_mapping(b, original_names, emitted_names, changed_names, "!")
            if (spec%pure_procedure) call b%append("pure ")
            call b%append("subroutine ")
            call b%append(chars(spec%name))
            call b%append("(")
            call append_arguments(b, spec, .false.)
            call b%append(")")
            call b%newline()
            if (spec%precision == PRECISION_REAL32) then
                call b%append("    use, intrinsic :: iso_fortran_env, only: real32")
            else if (spec%precision == PRECISION_MIXED) then
                call b%append("    use, intrinsic :: iso_fortran_env, only: real32, real64")
            else
                call b%append("    use, intrinsic :: iso_fortran_env, only: real64")
            end if
            call b%newline()
            call append_special_use(b, ir, spec)
            call b%append("    implicit none")
            call b%newline()
            if (size(spec%args) > 0) then
                if (spec%precision == PRECISION_REAL32 .or. &
                    spec%precision == PRECISION_MIXED) then
                    call append_declaration(b, "real(real32), intent(in)", spec%args)
                else
                    call append_declaration(b, "real(real64), intent(in)", spec%args)
                end if
            end if
            if (size(spec%outputs) > 0) then
                if (spec%precision == PRECISION_MIXED) then
                    call append_declaration(b, "real(real64), intent(out)", spec%outputs)
                else if (spec%precision == PRECISION_REAL32) then
                    call append_declaration(b, "real(real32), intent(out)", spec%outputs)
                else
                    call append_declaration(b, "real(real64), intent(out)", spec%outputs)
                end if
            end if
            if (count_compounds(ir, skip_nodes) > 0) then
                call append_temporary_declaration(b, prefix, ir, skip_nodes, &
                    spec%precision)
            end if
            if (emit_openmp) then
                call b%append("    !$omp declare target")
                call b%newline()
            end if
            if (emit_openacc) then
                call b%append("    !$acc routine seq")
                call b%newline()
            end if
        else
            call b%append("/* Generated by fortsym. Do not edit. */")
            call b%newline()
            call append_provenance(b, spec, "//")
            call b%append("#include <math.h>")
            call b%newline()
            call b%append('extern "C" __device__ __forceinline__')
            call b%newline()
            call b%append("void ")
            call b%append(chars(spec%name))
            call b%append("(")
            call append_arguments(b, spec, .true.)
            call b%append(")")
            call b%newline()
            call b%append("{")
            call b%newline()
        end if

        call b%newline()
        do k = 1, ir%n_nodes
            if (.not. is_compound(ir%nodes(k)%operation)) cycle
            if (skip_nodes(k)) cycle
            rhs = render_node(ir, k, prefix, backend, spec%policy, use_counts, &
                spec%precision, ok, message)
            if (.not. ok) error stop "validated kernel IR became unrenderable"
            if (backend == BACKEND_FORTRAN) then
                call b%append("    ")
                call b%append(prefix)
                call b%append(chars(str(k)))
                call b%append(" = ")
                call b%append(rhs)
            else
                if (spec%precision == PRECISION_REAL32 .or. &
                    spec%precision == PRECISION_MIXED) then
                    call b%append("    const float ")
                else
                    call b%append("    const double ")
                end if
                call b%append(prefix)
                call b%append(chars(str(k)))
                call b%append(" = ")
                call b%append(rhs)
                call b%append(";")
            end if
            call b%newline()
        end do

        do k = 1, size(ir%outputs)
            if (backend == BACKEND_FORTRAN) then
                call b%append("    ")
                call b%append(chars(spec%outputs(k)))
                call b%append(" = ")
                call b%append(operand_reference(ir, ir%outputs(k), prefix, &
                    backend, spec%precision))
            else
                call b%append("    *")
                call b%append(chars(spec%outputs(k)))
                call b%append(" = ")
                call b%append(operand_reference(ir, ir%outputs(k), prefix, &
                    backend, spec%precision))
                call b%append(";")
            end if
            call b%newline()
        end do

        if (backend == BACKEND_FORTRAN) then
            call b%append("end subroutine ")
            call b%append(chars(spec%name))
        else
            call b%append("}")
        end if
        call b%newline()
        source = b%to_str()
    end function emit_source

    subroutine append_special_use(b, ir, spec)
        type(strbuf_t), intent(inout) :: b
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        logical :: have_in, have_kn
        integer :: k
        character(:), allocatable :: module_name

        have_in = .false.
        have_kn = .false.
        do k = 1, ir%n_nodes
            if (ir%nodes(k)%operation /= IR_FUNCTION) cycle
            select case (chars(ir%nodes(k)%name))
            case ("besseli")
                have_in = .true.
            case ("besselk")
                have_kn = .true.
            end select
        end do
        if (.not. have_in .and. .not. have_kn) return

        module_name = chars(spec%special_module)
        if (len_trim(module_name) == 0) module_name = "fortnum_special"
        call b%append("    use "//trim(module_name)//", only: ")
        if (have_in) call b%append("bessel_in")
        if (have_in .and. have_kn) call b%append(", ")
        if (have_kn) call b%append("bessel_kn")
        call b%newline()
    end subroutine append_special_use

    subroutine append_name_mapping(b, original_names, emitted_names, changed_names, comment)
        type(strbuf_t), intent(inout) :: b
        type(str_t), intent(in), optional :: original_names(:), emitted_names(:)
        logical, intent(in), optional :: changed_names(:)
        character(*), intent(in) :: comment
        integer :: k

        if (.not. present(original_names) .or. .not. present(emitted_names) .or. &
            .not. present(changed_names)) return
        do k = 1, size(original_names)
            if (.not. changed_names(k)) cycle
            call b%append(comment//" Fortran symbol name mapping: ")
            call b%append(chars(original_names(k)))
            call b%append(" -> ")
            call b%append(chars(emitted_names(k)))
            call b%newline()
        end do
    end subroutine append_name_mapping

    subroutine validate(ir, spec, backend, ok, message)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        integer, intent(in) :: backend
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        integer :: k, j, operand, first, last, order_value
        real(real32) :: single_value
        character(:), allocatable :: prefix, temporary, module_name

        ok = .false.
        message = ""
        if (.not. precision_is_valid(spec%precision)) then
            message = "kernel emitter: precision choice is invalid"
            return
        end if
        if (.not. valid_fortran_name(chars(spec%name))) then
            message = "kernel emitter: kernel name is invalid"
            return
        end if
        if (.not. target_is_valid(spec%target)) then
            message = "kernel emitter: target identity is invalid"
            return
        end if
        if (backend == BACKEND_FORTRAN .and. spec%target == TARGET_METAL) then
            message = "kernel emitter: Metal target requires Metal emitter"
            return
        end if
        if (backend == BACKEND_FORTRAN .and. spec%target == TARGET_CUDA) then
            message = "kernel emitter: CUDA target requires CUDA emitter"
            return
        end if
        if (backend == BACKEND_CUDA .and. spec%target /= TARGET_DEFAULT .and. &
            spec%target /= TARGET_CUDA) then
            message = "kernel emitter: non-CUDA target requires Fortran emitter"
            return
        end if
        if (.not. allocated(spec%args)) then
            message = "kernel emitter: argument names are not allocated"
            return
        end if
        if (.not. allocated(spec%outputs)) then
            message = "kernel emitter: output names are not allocated"
            return
        end if
        if (size(spec%outputs) /= size(ir%outputs)) then
            message = "kernel emitter: output names do not match roots"
            return
        end if
        if (.not. allocated(ir%nodes) .or. .not. allocated(ir%operands)) then
            message = "kernel emitter: IR storage is not allocated"
            return
        end if
        if (ir%n_nodes /= size(ir%nodes) .or. &
            ir%n_operands /= size(ir%operands)) then
            message = "kernel emitter: IR counts do not match storage"
            return
        end if
        do k = 1, size(spec%args)
            if (.not. valid_fortran_name(chars(spec%args(k)))) then
                message = "kernel emitter: argument name is invalid"
                return
            end if
            if (duplicate_name(spec%args, k)) then
                message = "kernel emitter: argument names are duplicated"
                return
            end if
        end do
        do k = 1, size(spec%outputs)
            if (.not. valid_fortran_name(chars(spec%outputs(k)))) then
                message = "kernel emitter: output name is invalid"
                return
            end if
            if (duplicate_name(spec%outputs, k)) then
                message = "kernel emitter: output names are duplicated"
                return
            end if
            if (is_argument(chars(spec%outputs(k)), spec%args)) then
                message = "kernel emitter: input and output names overlap"
                return
            end if
        end do
        prefix = chars(spec%temp_prefix)
        if (len(prefix) == 0) prefix = "t"
        if (.not. valid_fortran_name(prefix)) then
            message = "kernel emitter: temporary prefix is invalid"
            return
        end if
        if (backend == BACKEND_FORTRAN .and. has_special_function(ir)) then
            module_name = chars(spec%special_module)
            if (len_trim(module_name) > 0) then
                if (.not. valid_fortran_name(trim(module_name))) then
                    message = "kernel emitter: special module name is invalid"
                    return
                end if
            end if
        end if

        do k = 1, ir%n_nodes
            first = ir%nodes(k)%first_operand
            last = first + ir%nodes(k)%n_operands - 1
            if (ir%nodes(k)%n_operands > 0) then
                if (first < 1 .or. last > ir%n_operands) then
                    message = "kernel emitter: operand slice is invalid"
                    return
                end if
                do j = first, last
                    operand = ir%operands(j)
                    if (operand < 1 .or. operand >= k) then
                        message = "kernel emitter: IR is not topological"
                        return
                    end if
                end do
            end if
            select case (ir%nodes(k)%operation)
            case (IR_LITERAL, IR_SYMBOL, IR_CONSTANT)
                if (ir%nodes(k)%n_operands /= 0) then
                    message = "kernel emitter: atom has operands"
                    return
                end if
            case (IR_ADD, IR_MUL)
                if (ir%nodes(k)%n_operands < 1) then
                    message = "kernel emitter: reduction has no operands"
                    return
                end if
            case (IR_POW)
                if (ir%nodes(k)%n_operands /= 2) then
                    message = "kernel emitter: power does not have two operands"
                    return
                end if
            case (IR_FUNCTION)
                if (ir%nodes(k)%n_operands < 1) then
                    message = "kernel emitter: function has no operands"
                    return
                end if
                if (.not. function_arity_ok(chars(ir%nodes(k)%name), &
                    ir%nodes(k)%n_operands)) then
                    message = "kernel emitter: wrong arity for function "// &
                        chars(ir%nodes(k)%name)
                    return
                end if
                if (backend == BACKEND_FORTRAN .and. &
                    integer_order_function(chars(ir%nodes(k)%name))) then
                    if (.not. literal_integer(ir, ir%operands(first), order_value)) then
                        message = "kernel emitter: Bessel order must be an integer literal"
                        return
                    end if
                end if
                if (.not. supported_function(chars(ir%nodes(k)%name), backend)) then
                    message = "kernel emitter: unsupported "//backend_name(backend)// &
                        " function "//chars(ir%nodes(k)%name)
                    return
                end if
            case default
                message = "kernel emitter: unknown IR operation"
                return
            end select
            if (ir%nodes(k)%operation == IR_SYMBOL) then
                if (.not. valid_fortran_name(chars(ir%nodes(k)%name))) then
                    message = "kernel emitter: symbol name is not a valid Fortran/CUDA identifier: "// &
                        chars(ir%nodes(k)%name)
                    return
                end if
                if (.not. is_argument(chars(ir%nodes(k)%name), spec%args)) then
                    message = "kernel emitter: symbol is not an input argument: "// &
                        chars(ir%nodes(k)%name)
                    return
                end if
            else if (ir%nodes(k)%operation == IR_CONSTANT) then
                if (.not. supported_constant(chars(ir%nodes(k)%name), backend)) then
                    message = "kernel emitter: unsupported "//backend_name(backend)// &
                        " constant "//chars(ir%nodes(k)%name)
                    return
                end if
            end if
            if ((spec%precision == PRECISION_REAL32 .or. &
                spec%precision == PRECISION_MIXED) .and. &
                ir%nodes(k)%operation == IR_LITERAL) then
                single_value = real(ir%nodes(k)%value, real32)
                if (.not. ieee_is_finite(single_value)) then
                    message = "kernel emitter: literal is not finite in real32"
                    return
                end if
            end if
            if (is_compound(ir%nodes(k)%operation)) then
                temporary = prefix//chars(str(k))
                if (is_argument(temporary, spec%args) .or. &
                    is_argument(temporary, spec%outputs)) then
                    message = "kernel emitter: temporary collides with an argument: "// &
                        temporary
                    return
                end if
            end if
        end do
        do k = 1, size(ir%outputs)
            if (ir%outputs(k) < 1 .or. ir%outputs(k) > ir%n_nodes) then
                message = "kernel emitter: output root is invalid"
                return
            end if
        end do
        ok = .true.
    end subroutine validate

    logical function duplicate_name(names, index)
        type(str_t), intent(in) :: names(:)
        integer, intent(in) :: index
        integer :: k

        duplicate_name = .false.
        do k = 1, index - 1
            if (chars(names(k)) == chars(names(index))) then
                duplicate_name = .true.
                return
            end if
        end do
    end function duplicate_name

    recursive function render_node(ir, index, prefix, backend, policy, use_counts, &
            precision, ok, message) result(text)
        type(kernel_ir_t), intent(in) :: ir
        integer, intent(in) :: index, backend
        character(*), intent(in) :: prefix
        type(kernel_emission_policy_t), intent(in) :: policy
        integer, intent(in) :: use_counts(:)
        integer, intent(in) :: precision
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        character(:), allocatable :: text
        type(strbuf_t) :: b
        character(:), allocatable :: name, rendered_child
        integer :: k, operand, exponent

        ok = .false.
        message = ""
        select case (ir%nodes(index)%operation)
        case (IR_LITERAL)
            text = literal_text(ir%nodes(index)%value, backend, precision)
        case (IR_SYMBOL)
            text = chars(ir%nodes(index)%name)
        case (IR_CONSTANT)
            name = chars(ir%nodes(index)%name)
            if (name == "pi") then
                text = constant_pi(backend, precision)
            else
                text = constant_e(backend, precision)
            end if
        case (IR_ADD, IR_MUL)
            call b%append("(")
            do k = 1, ir%nodes(index)%n_operands
                if (k > 1) then
                    if (ir%nodes(index)%operation == IR_ADD) then
                        call b%append(" + ")
                    else
                        call b%append(" * ")
                    end if
                end if
                operand = ir%operands(ir%nodes(index)%first_operand + k - 1)
                if (should_inline_fma(ir, index, operand, policy, use_counts)) then
                    rendered_child = render_node(ir, operand, prefix, backend, &
                        policy, use_counts, precision, ok, message)
                    if (.not. ok) return
                    call b%append(rendered_child)
                else
                    call b%append(operand_reference(ir, operand, prefix, backend, &
                        precision))
                end if
            end do
            call b%append(")")
            text = chars(b%to_str())
        case (IR_POW)
            operand = ir%operands(ir%nodes(index)%first_operand)
            if (policy%small_power_limit > 0 .and. &
                literal_integer(ir, ir%operands(ir%nodes(index)%first_operand + 1), &
                exponent) .and. exponent >= 2 .and. &
                exponent <= policy%small_power_limit) then
                call b%append("(")
                do k = 1, exponent
                    if (k > 1) call b%append(" * ")
                    call b%append(operand_reference(ir, operand, prefix, backend, &
                        precision))
                end do
                call b%append(")")
                text = chars(b%to_str())
                ok = .true.
                return
            end if
            call b%append("(")
            call b%append(operand_reference(ir, operand, prefix, backend, precision))
            if (backend == BACKEND_FORTRAN) then
                call b%append(" ** ")
            else
                call b%append(", ")
                call b%append(operand_reference(ir, &
                    ir%operands(ir%nodes(index)%first_operand + 1), prefix, backend, &
                    precision))
                call b%append(")")
                text = "pow"//chars(b%to_str())
                ok = .true.
                return
            end if
            call b%append(operand_reference(ir, &
                ir%operands(ir%nodes(index)%first_operand + 1), prefix, backend, &
                precision))
            call b%append(")")
            text = chars(b%to_str())
        case (IR_FUNCTION)
            name = function_name(chars(ir%nodes(index)%name), backend, precision)
            call b%append(name)
            call b%append("(")
            do k = 1, ir%nodes(index)%n_operands
                if (k > 1) call b%append(", ")
                operand = ir%operands(ir%nodes(index)%first_operand + k - 1)
                if (backend == BACKEND_FORTRAN .and. k == 1 .and. &
                    integer_order_function(chars(ir%nodes(index)%name))) then
                    call b%append(integer_order_text(ir, operand))
                else
                    call b%append(operand_reference(ir, operand, prefix, backend, &
                        precision))
                end if
            end do
            call b%append(")")
            text = chars(b%to_str())
        case default
            text = ""
            message = "kernel emitter: cannot render unknown operation"
            return
        end select
        ok = .true.
    end function render_node

    subroutine count_ir_uses(ir, use_counts)
        type(kernel_ir_t), intent(in) :: ir
        integer, allocatable, intent(out) :: use_counts(:)
        integer :: i, k, operand

        allocate (use_counts(ir%n_nodes), source=0)
        do i = 1, ir%n_nodes
            do k = 1, ir%nodes(i)%n_operands
                operand = ir%operands(ir%nodes(i)%first_operand + k - 1)
                use_counts(operand) = use_counts(operand) + 1
            end do
        end do
        do i = 1, size(ir%outputs)
            use_counts(ir%outputs(i)) = use_counts(ir%outputs(i)) + 1
        end do
    end subroutine count_ir_uses

    subroutine mark_fma_children(ir, policy, use_counts, skip_nodes)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emission_policy_t), intent(in) :: policy
        integer, intent(in) :: use_counts(:)
        logical, allocatable, intent(out) :: skip_nodes(:)
        integer :: i, k, operand

        allocate (skip_nodes(ir%n_nodes), source=.false.)
        if (.not. policy%shape_fma) return
        do i = 1, ir%n_nodes
            if (ir%nodes(i)%operation /= IR_ADD) cycle
            do k = 1, ir%nodes(i)%n_operands
                operand = ir%operands(ir%nodes(i)%first_operand + k - 1)
                if (should_inline_fma(ir, i, operand, policy, use_counts)) then
                    skip_nodes(operand) = .true.
                end if
            end do
        end do
    end subroutine mark_fma_children

    logical function should_inline_fma(ir, add_index, operand, policy, use_counts)
        type(kernel_ir_t), intent(in) :: ir
        integer, intent(in) :: add_index, operand
        type(kernel_emission_policy_t), intent(in) :: policy
        integer, intent(in) :: use_counts(:)

        should_inline_fma = .false.
        if (.not. policy%shape_fma) return
        if (ir%nodes(add_index)%operation /= IR_ADD) return
        if (operand < 1 .or. operand > ir%n_nodes) return
        should_inline_fma = ir%nodes(operand)%operation == IR_MUL .and. &
            ir%nodes(operand)%n_operands >= 2 .and. use_counts(operand) == 1
    end function should_inline_fma

    function operand_reference(ir, index, prefix, backend, precision) result(text)
        type(kernel_ir_t), intent(in) :: ir
        integer, intent(in) :: index, backend
        character(*), intent(in) :: prefix
        integer, intent(in) :: precision
        character(:), allocatable :: text

        if (is_compound(ir%nodes(index)%operation)) then
            text = prefix//chars(str(index))
        else
            text = render_atom(ir%nodes(index), backend, precision)
        end if
    end function operand_reference

    function render_atom(node, backend, precision) result(text)
        type(kernel_ir_node_t), intent(in) :: node
        integer, intent(in) :: backend
        integer, intent(in) :: precision
        character(:), allocatable :: text

        select case (node%operation)
        case (IR_LITERAL)
            text = literal_text(node%value, backend, precision)
        case (IR_SYMBOL)
            text = chars(node%name)
        case (IR_CONSTANT)
            if (chars(node%name) == "pi") then
                text = constant_pi(backend, precision)
            else
                text = constant_e(backend, precision)
            end if
        case default
            text = ""
        end select
    end function render_atom

    function literal_text(value, backend, precision) result(text)
        real(dp), intent(in) :: value
        integer, intent(in) :: backend
        integer, intent(in) :: precision
        character(:), allocatable :: text

        text = chars(str(value, "(es25.16e3)"))
        if (backend == BACKEND_FORTRAN) then
            if (precision == PRECISION_REAL32 .or. precision == PRECISION_MIXED) then
                text = text//"_real32"
            else
                text = text//"_real64"
            end if
        else if (precision == PRECISION_REAL32 .or. precision == PRECISION_MIXED) then
            text = text//"f"
        end if
        if (value < 0.0_dp) text = "("//text//")"
    end function literal_text

    function fortran_constant_text(name, kind_name, ok) result(text)
        ! Preserve the caller's precision instead of rounding through real64.
        character(*), intent(in) :: name, kind_name
        logical, intent(out) :: ok
        type(str_t) :: text

        ok = .true.
        select case (name)
        case ("pi")
            text = str(constant_pi(BACKEND_FORTRAN, PRECISION_REAL64, kind_name))
        case ("e")
            text = str(constant_e(BACKEND_FORTRAN, PRECISION_REAL64, kind_name))
        case default
            text = str("")
            ok = .false.
        end select
    end function fortran_constant_text

    function constant_pi(backend, precision, fortran_kind) result(text)
        integer, intent(in) :: backend
        integer, intent(in) :: precision
        character(*), intent(in), optional :: fortran_kind
        character(:), allocatable :: text, kind_name

        if (backend == BACKEND_FORTRAN) then
            kind_name = "real64"
            if (precision == PRECISION_REAL32 .or. precision == PRECISION_MIXED) then
                kind_name = "real32"
            end if
            if (present(fortran_kind)) kind_name = fortran_kind
            text = "acos(-1.0_"//kind_name//")"
        else if (precision == PRECISION_REAL32 .or. precision == PRECISION_MIXED) then
            text = "acosf(-1.0f)"
        else
            text = "acos(-1.0)"
        end if
    end function constant_pi

    function constant_e(backend, precision, fortran_kind) result(text)
        integer, intent(in) :: backend
        integer, intent(in) :: precision
        character(*), intent(in), optional :: fortran_kind
        character(:), allocatable :: text, kind_name

        if (backend == BACKEND_FORTRAN) then
            kind_name = "real64"
            if (precision == PRECISION_REAL32 .or. precision == PRECISION_MIXED) then
                kind_name = "real32"
            end if
            if (present(fortran_kind)) kind_name = fortran_kind
            text = "exp(1.0_"//kind_name//")"
        else if (precision == PRECISION_REAL32 .or. precision == PRECISION_MIXED) then
            text = "expf(1.0f)"
        else
            text = "exp(1.0)"
        end if
    end function constant_e

    function function_name(name, backend, precision) result(text)
        character(*), intent(in) :: name
        integer, intent(in) :: backend
        integer, intent(in) :: precision
        character(:), allocatable :: text

        if (backend == BACKEND_FORTRAN) then
            text = chars(fn_spelling(dialect(DIA_FORTRAN), name))
        else
            text = name
        end if
        if (backend == BACKEND_CUDA) then
            if (name == "abs") text = "fabs"
            if (name == "gamma") text = "tgamma"
            if (precision == PRECISION_REAL32 .or. precision == PRECISION_MIXED) then
                select case (name)
                case ("sin", "cos", "tan", "asin", "acos", "atan", "sinh", &
                        "cosh", "tanh", "asinh", "acosh", "atanh", "exp", &
                        "log", "sqrt", "erf", "erfc")
                    text = text//"f"
                case ("atan2")
                    text = "atan2f"
                case ("abs")
                    text = "fabsf"
                case ("gamma")
                    text = "tgammaf"
                end select
            end if
        end if
    end function function_name

    logical function supported_function(name, backend)
        character(*), intent(in) :: name
        integer, intent(in) :: backend

        supported_function = .false.
        if (backend == BACKEND_FORTRAN) then
            supported_function = fortran_function_supported(name)
            return
        end if
        select case (name)
        case ("sin", "cos", "tan", "asin", "acos", "atan", "atan2", &
                "sinh", "cosh", "tanh", "asinh", "acosh", "atanh", "exp", &
                "log", "sqrt", "abs", "erf", "erfc")
            supported_function = .true.
        case ("gamma")
            supported_function = backend == BACKEND_FORTRAN .or. &
                backend == BACKEND_CUDA
        end select
    end function supported_function

    logical function function_arity_ok(name, n)
        character(*), intent(in) :: name
        integer, intent(in) :: n

        function_arity_ok = fortran_function_arity_ok(name, n)
    end function function_arity_ok

    pure logical function integer_order_function(name) result(ok)
        character(*), intent(in) :: name

        ok = name == "besselj" .or. name == "bessely" .or. &
            name == "besseli" .or. name == "besselk" .or. &
            name == "elliptic_k_log_a" .or. name == "elliptic_k_log_b"
    end function integer_order_function

    logical function has_special_function(ir) result(found)
        type(kernel_ir_t), intent(in) :: ir
        integer :: k

        found = .false.
        do k = 1, ir%n_nodes
            if (ir%nodes(k)%operation /= IR_FUNCTION) cycle
            if (fortran_function_uses_special(chars(ir%nodes(k)%name))) then
                found = .true.
                return
            end if
        end do
    end function has_special_function

    function integer_order_text(ir, index) result(text)
        type(kernel_ir_t), intent(in) :: ir
        integer, intent(in) :: index
        character(:), allocatable :: text
        character(64) :: buffer
        integer :: value

        value = nint(ir%nodes(index)%value)
        write (buffer, "(i0)") value
        text = trim(buffer)
    end function integer_order_text

    logical function supported_constant(name, backend)
        character(*), intent(in) :: name
        integer, intent(in) :: backend

        supported_constant = name == "pi" .or. name == "e"
    end function supported_constant

    logical function is_argument(name, args)
        character(*), intent(in) :: name
        type(str_t), intent(in) :: args(:)
        integer :: k

        is_argument = .false.
        do k = 1, size(args)
            if (chars(args(k)) == name) then
                is_argument = .true.
                return
            end if
        end do
    end function is_argument

    logical function is_compound(operation)
        integer, intent(in) :: operation

        is_compound = operation == IR_ADD .or. operation == IR_MUL .or. &
            operation == IR_POW .or. operation == IR_FUNCTION
    end function is_compound

    integer function count_compounds(ir, skip_nodes)
        type(kernel_ir_t), intent(in) :: ir
        logical, intent(in), optional :: skip_nodes(:)
        integer :: k

        count_compounds = 0
        do k = 1, ir%n_nodes
            if (is_compound(ir%nodes(k)%operation)) count_compounds = &
                count_compounds + 1
            if (present(skip_nodes)) then
                if (skip_nodes(k) .and. is_compound(ir%nodes(k)%operation)) then
                    count_compounds = count_compounds - 1
                end if
            end if
        end do
    end function count_compounds

    subroutine append_arguments(b, spec, cuda)
        type(strbuf_t), intent(inout) :: b
        type(kernel_emit_spec_t), intent(in) :: spec
        logical, intent(in) :: cuda
        character(:), allocatable :: input_type, output_type
        integer :: k

        if (cuda) then
            if (spec%precision == PRECISION_REAL32 .or. &
                spec%precision == PRECISION_MIXED) then
                input_type = "const float "
            else
                input_type = "const double "
            end if
            if (spec%precision == PRECISION_MIXED) then
                output_type = "double* "
            else if (spec%precision == PRECISION_REAL32) then
                output_type = "float* "
            else
                output_type = "double* "
            end if
        else
            if (spec%precision == PRECISION_REAL32 .or. &
                spec%precision == PRECISION_MIXED) then
                input_type = "real(real32) "
            else
                input_type = "real(real64) "
            end if
            if (spec%precision == PRECISION_MIXED) then
                output_type = "real(real64) "
            else if (spec%precision == PRECISION_REAL32) then
                output_type = "real(real32) "
            else
                output_type = "real(real64) "
            end if
        end if

        do k = 1, size(spec%args)
            if (k > 1) call b%append(", ")
            if (cuda) call b%append(input_type)
            call b%append(chars(spec%args(k)))
        end do
        do k = 1, size(spec%outputs)
            if (size(spec%args) > 0 .or. k > 1) call b%append(", ")
            if (cuda) call b%append(output_type)
            call b%append(chars(spec%outputs(k)))
        end do
    end subroutine append_arguments

    subroutine append_declaration(b, declaration, names)
        type(strbuf_t), intent(inout) :: b
        character(*), intent(in) :: declaration
        type(str_t), intent(in) :: names(:)
        integer :: k

        call b%append("    ")
        call b%append(declaration)
        call b%append(" :: ")
        do k = 1, size(names)
            if (k > 1) call b%append(", ")
            call b%append(chars(names(k)))
        end do
        call b%newline()
    end subroutine append_declaration

    subroutine append_temporary_declaration(b, prefix, ir, skip_nodes, precision)
        type(strbuf_t), intent(inout) :: b
        character(*), intent(in) :: prefix
        type(kernel_ir_t), intent(in) :: ir
        logical, intent(in), optional :: skip_nodes(:)
        integer, intent(in) :: precision
        integer :: k
        logical :: first

        if (precision == PRECISION_REAL32 .or. precision == PRECISION_MIXED) then
            call b%append("    real(real32) :: ")
        else
            call b%append("    real(real64) :: ")
        end if
        first = .true.
        do k = 1, ir%n_nodes
            if (.not. is_compound(ir%nodes(k)%operation)) cycle
            if (present(skip_nodes)) then
                if (skip_nodes(k)) cycle
            end if
            if (.not. first) call b%append(", ")
            call b%append(prefix//chars(str(k)))
            first = .false.
        end do
        call b%newline()
    end subroutine append_temporary_declaration

    subroutine append_provenance(b, spec, comment)
        type(strbuf_t), intent(inout) :: b
        type(kernel_emit_spec_t), intent(in) :: spec
        character(*), intent(in) :: comment

        call b%append(comment//" Generator: ")
        call b%append(chars(spec%generator))
        call b%newline()
        if (len(chars(spec%generator_revision)) > 0) then
            call b%append(comment//" Generator revision: ")
            call b%append(chars(spec%generator_revision))
            call b%newline()
        end if
        call b%append(comment//" Regenerate with: ")
        if (len(chars(spec%regenerate_command)) > 0) then
            call b%append(chars(spec%regenerate_command))
        else
            call b%append("fo exec ")
            call b%append(chars(spec%generator))
        end if
        call b%newline()
        call b%newline()
    end subroutine append_provenance

    function backend_name(backend) result(name)
        integer, intent(in) :: backend
        character(:), allocatable :: name

        if (backend == BACKEND_CUDA) then
            name = "CUDA"
        else
            name = "Fortran"
        end if
    end function backend_name

end module fortsym_kernel_emit
