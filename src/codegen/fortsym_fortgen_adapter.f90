module fortsym_fortgen_adapter
    !! Symbolic sums and products appended to a typed FortGen graph, each stage in
    !! its own compute type.
    use, intrinsic :: iso_fortran_env, only: real32, real64
    use fortsym_expr, only: expr_t
    use fortsym_kernel_ir, only: lower_kernel_ir
    use fortsym_string, only: chars, str_t
    use fortgen_names, only: valid_fortran_name
    use fortgen_kernel_ir, only: kernel_ir_t, IR_LITERAL, IR_SYMBOL, IR_ADD, IR_MUL, &
        kernel_ir_validate_types, TYPE_REAL32, TYPE_REAL64
    implicit none
    private

    public :: real_stage_binding_t, append_real_stage

    type :: real_stage_binding_t
        type(str_t) :: name
        integer :: node = 0
    end type real_stage_binding_t

contains

    ! Stage symbols bind computed values without substituting their exact formulas.
    ! Failure leaves the destination graph intact; successful roots become outputs.
    subroutine append_real_stage(roots, scalar_type, bindings, target, outputs, ok, message)
        type(expr_t), intent(in) :: roots(:)
        integer, intent(in) :: scalar_type
        type(real_stage_binding_t), intent(in) :: bindings(:)
        type(kernel_ir_t), intent(inout) :: target
        integer, allocatable, intent(out) :: outputs(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(kernel_ir_t) :: source, work
        integer, allocatable :: mapping(:)
        integer :: i, j, k, first, n, left, right, old_nodes, old_operands, id
        character(:), allocatable :: name

        ok = .false.
        message = "real stage: compute type must be real32 or real64"
        if (scalar_type /= TYPE_REAL32 .and. scalar_type /= TYPE_REAL64) return
        message = "real stage: at least one root is required"
        if (size(roots) == 0) return
        work = target
        if (.not. allocated(work%nodes) .and. .not. allocated(work%operands) .and. &
            .not. allocated(work%outputs)) then
            allocate(work%nodes(0), work%operands(0), work%outputs(0))
            work%n_nodes = 0
            work%n_operands = 0
        end if
        call kernel_ir_validate_types(work, ok, message)
        if (.not. ok) return
        ok = .false.
        message = "real stage: destination must contain only typed real nodes"
        if (any(work%nodes%scalar_type /= TYPE_REAL32 .and. &
            work%nodes%scalar_type /= TYPE_REAL64)) return
        do i = 1, size(bindings)
            message = "real stage: invalid binding name"
            name = chars(bindings(i)%name)
            if (.not. valid_fortran_name(name)) return
            do j = 1, i - 1
                message = "real stage: duplicate binding name"
                if (name == chars(bindings(j)%name)) return
            end do
            message = "real stage: binding node is outside destination graph"
            id = bindings(i)%node
            if (id < 1 .or. id > work%n_nodes) return
            message = "real stage: binding type mismatch; insert an explicit cast"
            if (work%nodes(id)%scalar_type /= scalar_type) return
        end do
        call lower_kernel_ir(roots, source, ok, message)
        if (.not. ok) return
        ok = .false.
        allocate(mapping(source%n_nodes))
        old_nodes = work%n_nodes
        old_operands = work%n_operands
        ! A binary left fold needs at most one node per original operand.
        deallocate(work%nodes, work%operands)
        allocate(work%nodes(old_nodes + source%n_nodes + source%n_operands))
        allocate(work%operands(old_operands + 2*source%n_operands))
        if (old_nodes > 0) work%nodes(:old_nodes) = target%nodes
        if (old_operands > 0) work%operands(:old_operands) = target%operands
        do i = 1, source%n_nodes
            first = source%nodes(i)%first_operand
            n = source%nodes(i)%n_operands
            select case (source%nodes(i)%operation)
            case (IR_SYMBOL)
                name = chars(source%nodes(i)%name)
                message = "real stage: every symbol needs a binding: "//name
                mapping(i) = 0
                do j = 1, size(bindings)
                    if (name == chars(bindings(j)%name)) mapping(i) = bindings(j)%node
                end do
                if (mapping(i) == 0) return
            case (IR_LITERAL)
                message = "real stage: literal exceeds real32 range"
                if (scalar_type == TYPE_REAL32) then
                    if (abs(source%nodes(i)%value) > real(huge(0.0_real32), real64)) return
                end if
                mapping(i) = append_node(IR_LITERAL)
                work%nodes(mapping(i))%value = source%nodes(i)%value
            case (IR_ADD, IR_MUL)
                message = "real stage: arithmetic needs at least two operands"
                if (n < 2) return
                left = mapping(source%operands(first))
                do k = first + 1, first + n - 1
                    right = mapping(source%operands(k))
                    left = append_node(source%nodes(i)%operation, left, right)
                end do
                mapping(i) = left
            case default
                message = "real stage: unsupported operation (only literals, symbols, sums and products)"
                return
            end select
        end do
        work%nodes = work%nodes(:work%n_nodes)
        work%operands = work%operands(:work%n_operands)
        work%outputs = mapping(source%outputs)
        call kernel_ir_validate_types(work, ok, message)
        if (.not. ok) return
        outputs = work%outputs
        target = work
    contains
        integer function append_node(operation, a, b) result(node)
            integer, intent(in) :: operation
            integer, intent(in), optional :: a, b
            work%n_nodes = work%n_nodes + 1
            node = work%n_nodes
            work%nodes(node)%operation = operation
            work%nodes(node)%scalar_type = scalar_type
            work%nodes(node)%first_operand = work%n_operands + 1
            if (present(a) .and. present(b)) then
                work%nodes(node)%n_operands = 2
                work%operands(work%n_operands + 1:work%n_operands + 2) = [a, b]
                work%n_operands = work%n_operands + 2
            end if
        end function append_node
    end subroutine append_real_stage

end module fortsym_fortgen_adapter
