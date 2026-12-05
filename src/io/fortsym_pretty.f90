module fortsym_pretty
    ! Two-dimensional Unicode rendering in the style of SymPy's pprint:
    ! fractions stacked over a bar, exponents raised above their base, square
    ! roots with a radical and an overline, products joined by a centred dot,
    ! Greek letters and the constants pi, e, i and oo as symbols.
    !
    ! Every node becomes a box of equally wide text lines with a baseline, the
    ! row on which it joins its neighbours. Widths count UTF-8 code points.
    use, intrinsic :: iso_fortran_env, only: int64
    use fortsym_arena, only: NK_INT, NK_RAT, NK_REAL, NK_SYM, NK_CONST, NK_ADD, NK_MUL, &
        NK_POW, NK_FUNC
    use fortsym_string, only: str_t, str, chars
    use fortsym_expr, only: expr_t
    use fortsym_print, only: print_expr
    implicit none
    private
    public :: pretty_text

    type :: box_t
        type(str_t), allocatable :: lines(:)
        integer :: width = 0
        integer :: base = 1
    end type box_t

    integer, parameter :: PREC_ADD = 1, PREC_MUL = 2, PREC_POW = 3, PREC_ATOM = 4

contains

    !> The rendering of e, rows separated by new lines.
    function pretty_text(e) result(text)
        type(expr_t), intent(in) :: e
        character(:), allocatable :: text
        type(box_t) :: b
        integer :: k
        b = render(e)
        text = ""
        do k = 1, size(b%lines)
            if (k > 1) text = text//new_line("a")
            text = text//trim_right(chars(b%lines(k)))
        end do
    end function pretty_text

    recursive function render(e) result(b)
        type(expr_t), intent(in) :: e
        type(box_t) :: b
        select case (e%kind())
        case (NK_ADD)
            b = render_sum(e)
        case (NK_MUL)
            b = render_product(e)
        case (NK_POW)
            b = render_power(e)
        case (NK_FUNC)
            b = render_function(e)
        case (NK_SYM, NK_CONST)
            b = text_box(symbol_text(chars(e%name())))
        case (NK_RAT)
            b = fraction(text_box(itoa(abs(e%int_value()))), text_box(itoa(e%den_value())))
            if (e%int_value() < 0) b = beside(text_box("-"), b)
        case default
            b = text_box(chars(print_expr(e)))
        end select
    end function render

    recursive function render_sum(e) result(b)
        type(expr_t), intent(in) :: e
        type(box_t) :: b, term
        type(expr_t) :: t
        logical :: negative
        integer :: k
        do k = 1, e%nargs()
            t = e%arg(k)
            negative = is_negative_term(t)
            if (negative) then
                term = render_negated(t)
            else
                term = render(t)
            end if
            if (k == 1) then
                b = term
                if (negative) b = beside(text_box("-"), b)
            else if (negative) then
                b = beside(beside(b, text_box(" - ")), term)
            else
                b = beside(beside(b, text_box(" + ")), term)
            end if
        end do
    end function render_sum

    !> -t rendered without its sign.
    !> -t rendered without its sign.
    recursive function render_negated(t) result(b)
        type(expr_t), intent(in) :: t
        type(box_t) :: b
        if (t%kind() == NK_INT) then
            b = text_box(itoa(-t%int_value()))
        else if (t%kind() == NK_RAT) then
            b = fraction(text_box(itoa(-t%int_value())), text_box(itoa(t%den_value())))
        else
            b = product_box(t)
        end if
    end function render_negated

    recursive function render_product(e) result(b)
        type(expr_t), intent(in) :: e
        type(box_t) :: b
        b = product_box(e)
        if (is_negative_term(e)) b = beside(text_box("-"), b)
    end function render_product

    !> The product e without the sign of its numeric factor, the number first:
    !> factors with negative exponents form a denominator. A lone factor
    !> above or below the bar needs no parentheses.
    recursive function product_box(e) result(b)
        type(expr_t), intent(in) :: e
        type(box_t) :: b, numerator, denominator
        type(expr_t) :: f, exponent
        type(expr_t), allocatable :: above(:), below(:)
        integer, allocatable :: below_power(:)
        integer(int64) :: n, d
        logical :: have_num, have_den
        integer :: k
        n = 1
        d = 1
        allocate (above(0), below(0), below_power(0))
        do k = 1, e%nargs()
            f = e%arg(k)
            if (f%kind() == NK_INT .or. f%kind() == NK_RAT) then
                n = abs(f%int_value())
                if (f%kind() == NK_RAT) d = f%den_value()
                cycle
            end if
            if (f%kind() == NK_POW) then
                exponent = f%arg(2)
                if (exponent%kind() == NK_INT) then
                    if (exponent%int_value() < 0) then
                        below = [below, f%arg(1)]
                        below_power = [below_power, int(-exponent%int_value())]
                        cycle
                    end if
                end if
            end if
            above = [above, f]
        end do
        have_num = .false.
        if (n /= 1) call add_factor(numerator, have_num, text_box(itoa(n)))
        do k = 1, size(above)
            if (size(above) == 1 .and. n == 1 .and. size(below) + merge(1, 0, d /= 1) > 0) then
                call add_factor(numerator, have_num, render(above(k)))
            else
                call add_factor(numerator, have_num, operand(above(k), PREC_MUL))
            end if
        end do
        if (.not. have_num) numerator = text_box("1")
        have_den = .false.
        if (d /= 1) call add_factor(denominator, have_den, text_box(itoa(d)))
        do k = 1, size(below)
            if (below_power(k) /= 1) then
                call add_factor(denominator, have_den, raised(operand(below(k), PREC_POW), &
                    text_box(itoa(int(below_power(k), int64)))))
            else if (size(below) == 1 .and. d == 1) then
                call add_factor(denominator, have_den, render(below(k)))
            else
                call add_factor(denominator, have_den, operand(below(k), PREC_MUL))
            end if
        end do
        if (have_den) then
            b = fraction(numerator, denominator)
        else
            b = numerator
        end if
    end function product_box

    subroutine add_factor(acc, have, piece)
        type(box_t), intent(inout) :: acc
        logical, intent(inout) :: have
        type(box_t), intent(in) :: piece
        if (have) then
            acc = beside(beside(acc, text_box("⋅")), piece)
        else
            acc = piece
            have = .true.
        end if
    end subroutine add_factor

    recursive function render_power(e) result(b)
        type(expr_t), intent(in) :: e
        type(box_t) :: b
        type(expr_t) :: exponent
        exponent = e%arg(2)
        if (exponent%kind() == NK_RAT) then
            if (exponent%int_value() == 1 .and. exponent%den_value() == 2) then
                b = radical(render(e%arg(1)))
                return
            end if
        end if
        if (exponent%kind() == NK_INT) then
            if (exponent%int_value() == -1) then
                b = fraction(text_box("1"), render(e%arg(1)))
                return
            else if (exponent%int_value() < 0) then
                b = fraction(text_box("1"), raised(operand(e%arg(1), PREC_POW), &
                    text_box(itoa(-exponent%int_value()))))
                return
            end if
        end if
        b = raised(operand(e%arg(1), PREC_POW), render(exponent))
    end function render_power

    recursive function render_function(e) result(b)
        type(expr_t), intent(in) :: e
        type(box_t) :: b, args
        character(:), allocatable :: name, symbol
        integer :: k
        name = chars(e%name())
        symbol = relation_symbol(name)
        if (len(symbol) > 0 .and. e%nargs() >= 2) then
            b = render(e%arg(1))
            do k = 2, e%nargs()
                b = beside(beside(b, text_box(" "//symbol//" ")), render(e%arg(k)))
            end do
            return
        end if
        if (name == "sqrt" .and. e%nargs() == 1) then
            b = radical(render(e%arg(1)))
            return
        end if
        if (name == "exp" .and. e%nargs() == 1) then
            b = raised(text_box("ℯ"), render(e%arg(1)))
            return
        end if
        if (name == "abs" .and. e%nargs() == 1) then
            b = fenced(render(e%arg(1)), "│", "│", "│", "│", "│", "│", "│", "│")
            return
        end if
        do k = 1, e%nargs()
            if (k == 1) then
                args = render(e%arg(k))
            else
                args = beside(beside(args, text_box(", ")), render(e%arg(k)))
            end if
        end do
        if (e%nargs() == 0) args = text_box("")
        b = beside(text_box(symbol_text(name)), parenthesized(args))
    end function render_function

    !> e rendered, in parentheses when its precedence is below context.
    recursive function operand(e, context) result(b)
        type(expr_t), intent(in) :: e
        integer, intent(in) :: context
        type(box_t) :: b
        integer :: precedence
        b = render(e)
        select case (e%kind())
        case (NK_ADD)
            precedence = PREC_ADD
        case (NK_MUL)
            precedence = PREC_MUL
        case (NK_POW)
            precedence = PREC_POW
        case (NK_RAT)
            precedence = PREC_MUL
        case (NK_INT)
            precedence = PREC_ATOM
            if (e%int_value() < 0) precedence = PREC_ADD
        case default
            precedence = PREC_ATOM
        end select
        if (precedence < context .or. (context == PREC_POW .and. precedence == PREC_POW)) &
            b = parenthesized(b)
    end function operand

    ! ------------------------------------------------------------ boxes --

    function text_box(text) result(b)
        character(*), intent(in) :: text
        type(box_t) :: b
        allocate (b%lines(1))
        b%lines(1) = str(text)
        b%width = display_width(text)
        b%base = 1
    end function text_box

    !> a and b side by side, aligned on their baselines.
    function beside(a, b) result(c)
        type(box_t), intent(in) :: a, b
        type(box_t) :: c
        integer :: above, below, k, ra, rb
        above = max(a%base - 1, b%base - 1)
        below = max(size(a%lines) - a%base, size(b%lines) - b%base)
        allocate (c%lines(above + below + 1))
        c%base = above + 1
        c%width = a%width + b%width
        do k = 1, size(c%lines)
            ra = k - (c%base - a%base)
            rb = k - (c%base - b%base)
            c%lines(k) = str(row(a, ra)//row(b, rb))
        end do
    end function beside

    !> numerator over a bar over denominator, both centred.
    function fraction(numerator, denominator) result(c)
        type(box_t), intent(in) :: numerator, denominator
        type(box_t) :: c
        integer :: w, k
        w = max(numerator%width, denominator%width)
        allocate (c%lines(size(numerator%lines) + 1 + size(denominator%lines)))
        do k = 1, size(numerator%lines)
            c%lines(k) = str(centred(chars(numerator%lines(k)), numerator%width, w))
        end do
        c%lines(size(numerator%lines) + 1) = str(repeat_text("─", w))
        do k = 1, size(denominator%lines)
            c%lines(size(numerator%lines) + 1 + k) = &
                str(centred(chars(denominator%lines(k)), denominator%width, w))
        end do
        c%width = w
        c%base = size(numerator%lines) + 1
    end function fraction

    !> base with exponent set above its top row, to its right.
    function raised(base, exponent) result(c)
        type(box_t), intent(in) :: base, exponent
        type(box_t) :: c
        integer :: k, h
        h = size(exponent%lines)
        allocate (c%lines(h + size(base%lines)))
        do k = 1, h
            c%lines(k) = str(repeat(" ", base%width)//chars(exponent%lines(k)))
        end do
        do k = 1, size(base%lines)
            c%lines(h + k) = str(chars(base%lines(k))//repeat(" ", exponent%width))
        end do
        c%width = base%width + exponent%width
        c%base = h + base%base
    end function raised

    !> The radical sign before the box and a bar over it.
    !> The radical before the box and a bar over it.
    function radical(inner) result(c)
        type(box_t), intent(in) :: inner
        type(box_t) :: c
        integer :: k, h
        h = size(inner%lines)
        allocate (c%lines(h + 1))
        c%lines(1) = str(" "//repeat_text("_", inner%width))
        do k = 1, h
            if (k == h) then
                c%lines(k + 1) = str("√"//chars(inner%lines(k)))
            else
                c%lines(k + 1) = str(" "//chars(inner%lines(k)))
            end if
        end do
        c%width = inner%width + 1
        c%base = inner%base + 1
    end function radical

    function parenthesized(inner) result(c)
        type(box_t), intent(in) :: inner
        type(box_t) :: c
        c = fenced(inner, "(", ")", "⎛", "⎜", "⎝", "⎞", "⎟", "⎠")
    end function parenthesized

    !> inner between delimiters: single characters for one row, else the
    !> upper, middle and lower pieces.
    !> inner between delimiters: one character each for one row, else the
    !> upper, middle and lower pieces on both sides.
    function fenced(inner, left, right, upper, middle, lower, rupper, rmiddle, rlower) &
            result(c)
        type(box_t), intent(in) :: inner
        character(*), intent(in) :: left, right, upper, middle, lower
        character(*), intent(in) :: rupper, rmiddle, rlower
        type(box_t) :: c
        integer :: k, h
        h = size(inner%lines)
        allocate (c%lines(h))
        do k = 1, h
            if (h == 1) then
                c%lines(k) = str(left//chars(inner%lines(k))//right)
            else if (k == 1) then
                c%lines(k) = str(upper//chars(inner%lines(k))//rupper)
            else if (k == h) then
                c%lines(k) = str(lower//chars(inner%lines(k))//rlower)
            else
                c%lines(k) = str(middle//chars(inner%lines(k))//rmiddle)
            end if
        end do
        c%width = inner%width + 2
        c%base = inner%base
    end function fenced

    !> Row r of b, or blanks of its width outside it.
    function row(b, r) result(text)
        type(box_t), intent(in) :: b
        integer, intent(in) :: r
        character(:), allocatable :: text
        if (r < 1 .or. r > size(b%lines)) then
            text = repeat(" ", b%width)
        else
            text = chars(b%lines(r))
        end if
    end function row

    function centred(text, width, total) result(out)
        character(*), intent(in) :: text
        integer, intent(in) :: width, total
        character(:), allocatable :: out
        integer :: left
        left = (total - width)/2
        out = repeat(" ", left)//text//repeat(" ", total - width - left)
    end function centred

    function repeat_text(piece, n) result(out)
        character(*), intent(in) :: piece
        integer, intent(in) :: n
        character(:), allocatable :: out
        integer :: k
        out = ""
        do k = 1, n
            out = out//piece
        end do
    end function repeat_text

    !> Code points in UTF-8 text: bytes that are not continuation bytes.
    pure integer function display_width(text) result(n)
        character(*), intent(in) :: text
        integer :: k
        n = 0
        do k = 1, len(text)
            if (iand(ichar(text(k:k)), 192) /= 128) n = n + 1
        end do
    end function display_width

    function trim_right(text) result(out)
        character(*), intent(in) :: text
        character(:), allocatable :: out
        out = trim(text)
    end function trim_right

    ! ------------------------------------------------------------ names --

    logical function is_negative_term(t) result(yes)
        type(expr_t), intent(in) :: t
        type(expr_t) :: c
        integer :: k
        yes = .false.
        select case (t%kind())
        case (NK_INT, NK_RAT)
            yes = t%int_value() < 0
        case (NK_REAL)
            yes = t%real_value() < 0.0d0
        case (NK_MUL)
            do k = 1, t%nargs()
                c = t%arg(k)
                if (c%kind() == NK_INT .or. c%kind() == NK_RAT) yes = c%int_value() < 0
            end do
        end select
    end function is_negative_term

    function symbol_text(name) result(text)
        character(*), intent(in) :: name
        character(:), allocatable :: text
        select case (name)
        case ("pi"); text = "π"
        case ("e"); text = "ℯ"
        case ("I", "i"); text = "ⅈ"
        case ("oo"); text = "∞"
        case ("zoo"); text = "zoo"
        case ("alpha"); text = "α"
        case ("beta"); text = "β"
        case ("gamma"); text = "γ"
        case ("delta"); text = "δ"
        case ("epsilon"); text = "ε"
        case ("zeta"); text = "ζ"
        case ("eta"); text = "η"
        case ("theta"); text = "θ"
        case ("kappa"); text = "κ"
        case ("lambda"); text = "λ"
        case ("mu"); text = "μ"
        case ("nu"); text = "ν"
        case ("xi"); text = "ξ"
        case ("rho"); text = "ρ"
        case ("sigma"); text = "σ"
        case ("tau"); text = "τ"
        case ("phi"); text = "φ"
        case ("chi"); text = "χ"
        case ("psi"); text = "ψ"
        case ("omega"); text = "ω"
        case ("Gamma"); text = "Γ"
        case ("Delta"); text = "Δ"
        case ("Theta"); text = "Θ"
        case ("Lambda"); text = "Λ"
        case ("Sigma"); text = "Σ"
        case ("Phi"); text = "Φ"
        case ("Psi"); text = "Ψ"
        case ("Omega"); text = "Ω"
        case default; text = name
        end select
    end function symbol_text

    function relation_symbol(name) result(symbol)
        character(*), intent(in) :: name
        character(:), allocatable :: symbol
        select case (name)
        case ("Less"); symbol = "<"
        case ("LessEqual"); symbol = "≤"
        case ("Greater"); symbol = ">"
        case ("GreaterEqual"); symbol = "≥"
        case ("Equal"); symbol = "="
        case ("Unequal"); symbol = "≠"
        case ("And"); symbol = "∧"
        case ("Or"); symbol = "∨"
        case default; symbol = ""
        end select
    end function relation_symbol

    function itoa(n) result(text)
        integer(int64), intent(in) :: n
        character(:), allocatable :: text
        character(len=24) :: buffer
        write (buffer, '(i0)') n
        text = trim(buffer)
    end function itoa
end module fortsym_pretty
