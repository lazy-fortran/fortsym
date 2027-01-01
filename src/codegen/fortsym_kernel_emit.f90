module fortsym_kernel_emit
    ! Source of symbolic kernels, written by FortGen.
    !
    ! FortGen owns the kernel IR, the layout of the text and every backend. This
    ! module lowers expressions, states the choices of fortsym (producer,
    ! threaded batches, batch module) and emits tables of exact numbers.
    use fortsym_string, only: str_t, strbuf_t, str, chars
    use fortsym_expr, only: expr_t
    use fortsym_quadratic, only: quadratic_t
    use fortsym_dialect, only: dialect, DIA_FORTRAN
    use fortsym_print, only: print_expr_in
    use fortsym_kernel_ir, only: kernel_ir_t, lower_kernel_ir
    use fortgen_kernel_emit, only: kernel_emission_policy_t, &
        fg_kernel_emit_spec_t => kernel_emit_spec_t, &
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
        fg_emit_fortran_batch_ir => emit_fortran_batch_ir, &
        TARGET_DEFAULT, TARGET_FORTRAN_CPU, TARGET_FORTRAN_OPENMP_TARGET, &
        TARGET_FORTRAN_OPENACC, TARGET_FORTRAN_OPENMP_TARGET_AND_OPENACC, &
        TARGET_CUDA, TARGET_FORTRAN_OPENMP_SIMD, TARGET_METAL, target_name, &
        PRECISION_REAL64, PRECISION_REAL32, PRECISION_MIXED, precision_name
    use fortgen_batch_layout, only: GROUP_INPUT, GROUP_OUTPUT
    use fortgen_tensor_emit, only: tensor_kernel_spec_t, &
        fg_tensor_fortran => emit_tensor_fortran, fg_tensor_cuda => emit_tensor_cuda
    use fortgen_layout, only: wrap_fortran_source
    use fortgen_names, only: valid_fortran_name, same_fortran_name
    use fortgen_precision_emit, only: fg_emit_family => emit_cpu_precision_variants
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


    integer, parameter :: FRAMEWORK_JAX = 1, FRAMEWORK_TORCH = 2, FRAMEWORK_WARP = 3

    interface emit_table
        module procedure emit_table_expr_1d
        module procedure emit_table_expr_2d
        module procedure emit_table_quadratic_1d
        module procedure emit_table_quadratic_2d
    end interface emit_table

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
        !! ever call intrinsics on their arguments, so purity is always sound.
        !! Ignored by the CUDA backend, which has no such concept.
        logical :: pure_procedure = .true.
        !> Optional module supplying nonstandard special functions. An empty
        !> value selects the consumer-standard `fortnum_special` umbrella.
        type(str_t) :: special_module
        !> Names of `args` with one value for all points: scalars of the batch
        !> driver and in the `uniform(...)` clause of the OpenMP SIMD leaf.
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
        type(kernel_ir_t) :: ir

        call lower_kernel_ir(roots, ir, ok, message)
        if (ok) source = fg_tensor_fortran(ir, fortgen_spec(leaf), tensor, ok, message)
    end function emit_tensor_fortran

    function emit_tensor_cuda(roots, leaf, tensor, ok, message) result(source)
        type(expr_t), intent(in) :: roots(:)
        type(kernel_emit_spec_t), intent(in) :: leaf
        type(tensor_kernel_spec_t), intent(in) :: tensor
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source
        type(kernel_ir_t) :: ir

        call lower_kernel_ir(roots, ir, ok, message)
        if (ok) source = fg_tensor_cuda(ir, fortgen_spec(leaf), tensor, ok, message)
    end function emit_tensor_cuda

    function emit_cpu_precision_kernels(roots, spec, ok, message, compute) result(source)
        !! Lower the mathematical definition once; FortGen owns format emission.
        type(expr_t), intent(in) :: roots(:)
        type(kernel_emit_spec_t), intent(in) :: spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        integer, intent(in), optional :: compute
        type(str_t) :: source
        type(kernel_ir_t) :: ir

        call lower_kernel_ir(roots, ir, ok, message)
        if (ok) source = fg_emit_family(ir, fortgen_spec(spec), ok, message, compute)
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

    function fortgen_spec(spec) result(fg_spec)
        type(kernel_emit_spec_t), intent(in) :: spec
        type(fg_kernel_emit_spec_t) :: fg_spec

        fg_spec%name = spec%name
        if (allocated(spec%args)) fg_spec%args = spec%args
        if (allocated(spec%outputs)) fg_spec%outputs = spec%outputs
        if (allocated(spec%uniform)) fg_spec%uniform = spec%uniform
        fg_spec%temp_prefix = spec%temp_prefix
        fg_spec%target = spec%target
        fg_spec%policy = spec%policy
        fg_spec%precision = spec%precision
        fg_spec%pure_procedure = spec%pure_procedure
        fg_spec%special_module = spec%special_module
        fg_spec%producer = str("fortsym")
        fg_spec%generator = spec%generator
        fg_spec%generator_revision = spec%generator_revision
        fg_spec%regenerate_command = spec%regenerate_command
    end function fortgen_spec

    function emit_fortran_kernel_ir(ir, spec, ok, message) result(source)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source

        source = fg_emit_fortran_kernel_ir(ir, fortgen_spec(spec), ok, message)
    end function emit_fortran_kernel_ir

    !> Emit a Python function through FortGen. The spec target must be
    !> TARGET_DEFAULT; the imaginary unit is emitted as `1j`.
    function emit_python_kernel_ir(ir, spec, ok, message) result(source)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source

        source = fg_emit_python_kernel_ir(ir, fortgen_spec(spec), ok, message)
    end function emit_python_kernel_ir

    !> NVIDIA Warp `@wp.func` of the kernel through FortGen.
    function emit_warp_kernel_ir(ir, spec, ok, message) result(source)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source

        source = fg_emit_warp_kernel_ir(ir, fortgen_spec(spec), ok, message)
    end function emit_warp_kernel_ir

    function emit_cuda_device_ir(ir, spec, ok, message) result(source)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source

        source = fg_emit_cuda_device_ir(ir, fortgen_spec(spec), ok, message)
    end function emit_cuda_device_ir

    function emit_metal_device_ir(ir, spec, ok, message) result(source)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source

        source = fg_emit_metal_device_ir(ir, fortgen_spec(spec), ok, message)
    end function emit_metal_device_ir

    function emit_cuda_batch_ir(ir, spec, ok, message) result(source)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source

        source = fg_emit_cuda_batch_ir(ir, fortgen_spec(spec), ok, message)
    end function emit_cuda_batch_ir

    !> The kernel as JAX, PyTorch or Warp source through FortGen.
    function emit_framework_kernel_ir(ir, spec, framework, ok, message) result(source)
        type(kernel_ir_t), intent(in) :: ir
        type(kernel_emit_spec_t), intent(in) :: spec
        integer, intent(in) :: framework
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source

        select case (framework)
        case (FRAMEWORK_JAX)
            source = fg_emit_jax_kernel_ir(ir, fortgen_spec(spec), ok, message)
        case (FRAMEWORK_TORCH)
            source = fg_emit_torch_kernel_ir(ir, fortgen_spec(spec), ok, message)
        case default
            source = fg_emit_warp_kernel_ir(ir, fortgen_spec(spec), ok, message)
        end select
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

        select case (framework)
        case (FRAMEWORK_JAX)
            source = fg_emit_jax_grad_ir(ir, fortgen_spec(spec), vjp_ir, &
                fortgen_spec(vjp_spec), ok, message)
        case (FRAMEWORK_TORCH)
            source = fg_emit_torch_grad_ir(ir, fortgen_spec(spec), vjp_ir, &
                fortgen_spec(vjp_spec), ok, message)
        case default
            source = fg_emit_warp_grad_ir(ir, fortgen_spec(spec), vjp_ir, &
                fortgen_spec(vjp_spec), ok, message)
        end select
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

        source = fg_emit_fortad_rule_ir(ir, fortgen_spec(spec), jvp_ir, &
            fortgen_spec(jvp_spec), vjp_ir, fortgen_spec(vjp_spec), ok, message)
    end function emit_fortad_rule_ir

    !> The Warp `@wp.func` of `ir` and its `@wp.func_grad` from `vjp_ir`, the
    !> reverse derivative, through FortGen.
    function emit_warp_grad_ir(ir, spec, vjp_ir, vjp_spec, ok, message) result(source)
        type(kernel_ir_t), intent(in) :: ir, vjp_ir
        type(kernel_emit_spec_t), intent(in) :: spec, vjp_spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t) :: source

        source = fg_emit_warp_grad_ir(ir, fortgen_spec(spec), vjp_ir, &
            fortgen_spec(vjp_spec), ok, message)
    end function emit_warp_grad_ir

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
        type(fg_kernel_emit_spec_t) :: fg_spec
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
        fg_spec = fortgen_spec(spec)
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
            fg_spec%layout%names(g) = spec%args(k)
            fg_spec%layout%roles(g) = GROUP_INPUT
            fg_spec%layout%arg_group(k) = g
        end do
        do k = 1, size(spec%outputs)
            g = g + 1
            fg_spec%layout%names(g) = spec%outputs(k)
            fg_spec%layout%roles(g) = GROUP_OUTPUT
            fg_spec%layout%output_group(k) = g
        end do
        text = chars(fg_emit_fortran_batch_ir(ir, fg_spec, ok, message))
        if (.not. ok) return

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

    !> The named constant as Fortran text in the caller's kind, so that it is
    !> not rounded through real64.
    function fortran_constant_text(name, kind_name, ok) result(text)
        character(*), intent(in) :: name, kind_name
        logical, intent(out) :: ok
        type(str_t) :: text

        ok = .true.
        select case (name)
        case ("pi")
            text = str("acos(-1.0_"//kind_name//")")
        case ("e")
            text = str("exp(1.0_"//kind_name//")")
        case default
            ok = .false.
        end select
    end function fortran_constant_text

end module fortsym_kernel_emit
