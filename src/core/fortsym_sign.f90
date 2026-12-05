module fortsym_sign
    ! Sign facts inferred from the facts recorded for symbols.
    !
    ! An expression gets the set of signs it can take, a subset of
    ! {negative, zero, positive}, and whether it is known to be real.
    ! Numbers, pi and e have their sign; symbols take theirs from the
    ! assumption context; sums of nonnegative terms are nonnegative, and
    ! positive if one term is; products multiply the sign sets; an even power
    ! of a real is nonnegative; a power of a positive base, exp of a real,
    ! cosh of a real are positive; sqrt and abs are nonnegative; sinh, tanh,
    ! asinh and atan of a real keep its sign. Anything else is unknown.
    use fortsym_arena, only: NK_INT, NK_RAT, NK_REAL, NK_BIG_INT, NK_BIG_RAT, NK_SYM, &
        NK_CONST, NK_ADD, NK_MUL, NK_POW, NK_FUNC
    use fortsym_string, only: chars
    use fortsym_expr, only: expr_t
    use fortsym_assume, only: assumption_context_t, FACT_REAL, FACT_POSITIVE, &
        FACT_NONNEGATIVE, FACT_NONZERO, FACT_ZERO, FACT_NEGATIVE, FACT_NONPOSITIVE
    implicit none
    private
    public :: implied_fact

    integer, parameter :: NEG = 1, ZER = 2, POS = 4, ANY_SIGN = 7

contains

    !> True when fact holds for e, recorded for e itself or inferred from its
    !> parts.
    logical function implied_fact(context, e, fact) result(yes)
        type(assumption_context_t), intent(in) :: context
        type(expr_t), intent(in) :: e
        integer, intent(in) :: fact
        integer :: mask
        logical :: real_value
        yes = context%has(e, fact)
        if (yes) return
        call infer(context, e, mask, real_value)
        yes = .true.
        if (iand(fact, FACT_REAL) /= 0) yes = yes .and. real_value
        if (iand(fact, FACT_POSITIVE) /= 0) yes = yes .and. real_value .and. mask == POS
        if (iand(fact, FACT_NONNEGATIVE) /= 0) yes = yes .and. real_value .and. &
            iand(mask, NEG) == 0
        if (iand(fact, FACT_NONZERO) /= 0) yes = yes .and. real_value .and. iand(mask, ZER) == 0
        if (iand(fact, FACT_ZERO) /= 0) yes = yes .and. mask == ZER
        if (iand(fact, FACT_NEGATIVE) /= 0) yes = yes .and. real_value .and. mask == NEG
        if (iand(fact, FACT_NONPOSITIVE) /= 0) yes = yes .and. real_value .and. &
            iand(mask, POS) == 0
        if (iand(fact, not(ior(ior(ior(FACT_REAL, FACT_POSITIVE), ior(FACT_NONNEGATIVE, &
            FACT_NONZERO)), ior(ior(FACT_ZERO, FACT_NEGATIVE), FACT_NONPOSITIVE)))) /= 0) &
            yes = .false.
    end function implied_fact

    recursive subroutine infer(context, e, mask, real_value)
        type(assumption_context_t), intent(in) :: context
        type(expr_t), intent(in) :: e
        integer, intent(out) :: mask
        logical, intent(out) :: real_value
        type(expr_t) :: exponent
        integer :: part, i
        logical :: part_real
        character(:), allocatable :: name

        mask = ANY_SIGN
        real_value = .false.
        select case (e%kind())
        case (NK_INT, NK_RAT, NK_BIG_INT, NK_BIG_RAT)
            real_value = .true.
            mask = sign_mask_of_integer_part(e)
        case (NK_REAL)
            real_value = .true.
            if (e%real_value() > 0.0d0) then
                mask = POS
            else if (e%real_value() < 0.0d0) then
                mask = NEG
            else
                mask = ZER
            end if
        case (NK_CONST)
            name = chars(e%name())
            if (name == "pi" .or. name == "e") then
                mask = POS
                real_value = .true.
            end if
        case (NK_SYM)
            call symbol_mask(context, e, mask, real_value)
        case (NK_ADD)
            call infer(context, e%arg(1), mask, real_value)
            do i = 2, e%nargs()
                call infer(context, e%arg(i), part, part_real)
                real_value = real_value .and. part_real
                mask = sum_mask(mask, part)
            end do
            if (.not. real_value) mask = ANY_SIGN
        case (NK_MUL)
            call infer(context, e%arg(1), mask, real_value)
            do i = 2, e%nargs()
                call infer(context, e%arg(i), part, part_real)
                real_value = real_value .and. part_real
                mask = product_mask(mask, part)
            end do
            if (.not. real_value) mask = ANY_SIGN
        case (NK_POW)
            exponent = e%arg(2)
            call infer(context, e%arg(1), part, part_real)
            if (exponent%kind() == NK_INT) then
                if (.not. part_real) return
                real_value = .true.
                if (exponent%int_value() == 0) then
                    mask = POS
                else if (mod(exponent%int_value(), 2_8) == 0) then
                    mask = POS
                    if (iand(part, ZER) /= 0) mask = ior(POS, ZER)
                else
                    mask = part
                end if
                if (exponent%int_value() < 0) mask = iand(mask, not(ZER))
                if (mask == 0) mask = ANY_SIGN
            else if (is_euler(e%arg(1))) then
                call infer(context, exponent, part, part_real)
                if (part_real) then
                    mask = POS
                    real_value = .true.
                end if
            else if (part_real .and. part == POS) then
                call infer(context, exponent, part, part_real)
                if (part_real) then
                    mask = POS
                    real_value = .true.
                end if
            else if (part_real .and. iand(part, NEG) == 0) then
                call infer(context, exponent, part, part_real)
                if (part_real .and. part == POS) then
                    mask = ior(POS, ZER)
                    real_value = .true.
                end if
            end if
        case (NK_FUNC)
            if (e%nargs() /= 1) return
            name = chars(e%name())
            call infer(context, e%arg(1), part, part_real)
            select case (name)
            case ("exp", "cosh")
                if (part_real) then
                    mask = POS
                    real_value = .true.
                end if
            case ("sqrt")
                if (part_real .and. iand(part, NEG) == 0) then
                    real_value = .true.
                    mask = part
                end if
            case ("abs")
                real_value = .true.
                mask = ior(POS, ZER)
                if (part_real .and. iand(part, ZER) == 0) mask = POS
            case ("sinh", "tanh", "asinh", "atan")
                if (part_real) then
                    real_value = .true.
                    mask = part
                end if
            end select
        end select
    end subroutine infer

    subroutine symbol_mask(context, e, mask, real_value)
        type(assumption_context_t), intent(in) :: context
        type(expr_t), intent(in) :: e
        integer, intent(out) :: mask
        logical, intent(out) :: real_value
        mask = ANY_SIGN
        real_value = context%has(e, FACT_REAL)
        if (context%has(e, FACT_POSITIVE)) then
            mask = POS
        else if (context%has(e, FACT_NEGATIVE)) then
            mask = NEG
        else if (context%has(e, FACT_ZERO)) then
            mask = ZER
        else
            if (context%has(e, FACT_NONNEGATIVE)) mask = iand(mask, not(NEG))
            if (context%has(e, FACT_NONPOSITIVE)) mask = iand(mask, not(POS))
            if (context%has(e, FACT_NONZERO)) mask = iand(mask, not(ZER))
        end if
        if (mask /= ANY_SIGN) real_value = .true.
    end subroutine symbol_mask

    integer function sign_mask_of_integer_part(e) result(mask)
        type(expr_t), intent(in) :: e
        character(:), allocatable :: text
        if (e%kind() == NK_INT .or. e%kind() == NK_RAT) then
            if (e%int_value() > 0) then
                mask = POS
            else if (e%int_value() < 0) then
                mask = NEG
            else
                mask = ZER
            end if
            return
        end if
        ! Big exact numbers are never zero; the sign is the leading character.
        text = chars(e%name())
        mask = POS
        if (len(text) > 0) then
            if (text(1:1) == "-") mask = NEG
        end if
    end function sign_mask_of_integer_part

    !> Signs a + b can take for a in mask a_mask and b in b_mask.
    integer function sum_mask(a_mask, b_mask) result(mask)
        integer, intent(in) :: a_mask, b_mask
        if (iand(ior(a_mask, b_mask), NEG) == 0) then
            ! Both nonnegative: positive unless both can be zero.
            if (a_mask == POS .or. b_mask == POS) then
                mask = POS
            else
                mask = ior(POS, ZER)
            end if
        else if (iand(ior(a_mask, b_mask), POS) == 0) then
            if (a_mask == NEG .or. b_mask == NEG) then
                mask = NEG
            else
                mask = ior(NEG, ZER)
            end if
        else
            mask = ANY_SIGN
        end if
    end function sum_mask

    !> Signs a b can take.
    integer function product_mask(a_mask, b_mask) result(mask)
        integer, intent(in) :: a_mask, b_mask
        mask = 0
        if (iand(a_mask, ZER) /= 0 .or. iand(b_mask, ZER) /= 0) mask = ior(mask, ZER)
        if ((iand(a_mask, POS) /= 0 .and. iand(b_mask, POS) /= 0) .or. &
            (iand(a_mask, NEG) /= 0 .and. iand(b_mask, NEG) /= 0)) mask = ior(mask, POS)
        if ((iand(a_mask, POS) /= 0 .and. iand(b_mask, NEG) /= 0) .or. &
            (iand(a_mask, NEG) /= 0 .and. iand(b_mask, POS) /= 0)) mask = ior(mask, NEG)
    end function product_mask

    logical function is_euler(e)
        type(expr_t), intent(in) :: e
        is_euler = .false.
        if (e%kind() == NK_CONST) is_euler = chars(e%name()) == "e"
    end function is_euler
end module fortsym_sign
