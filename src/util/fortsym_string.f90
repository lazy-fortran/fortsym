module fortsym_string
    ! FortGen's string value and append buffer, and the names of generated
    ! Fortran variables built from them.
    use fortgen_string, only: str_t, strbuf_t, str, chars, len_str, compare_str, &
        operator(//), operator(==), operator(/=), assignment(=)
    implicit none
    private

    public :: str_t, strbuf_t
    public :: str, chars, len_str, compare_str
    public :: itoa, indexed, words
    public :: operator(//), operator(==), operator(/=)
    public :: assignment(=)

    !> Generated Fortran names: indexed('jac', 1, 2) is 'jac(1, 2)'.
    interface indexed
        module procedure indexed1, indexed2
    end interface indexed

contains

    !> Decimal text of an integer, for building names such as 'x'//itoa(2).
    pure function itoa(i) result(text)
        integer, intent(in) :: i
        character(:), allocatable :: text
        character(16) :: buffer

        write (buffer, '(i0)') i
        text = trim(buffer)
    end function itoa

    pure function indexed1(name, i) result(text)
        character(*), intent(in) :: name
        integer, intent(in) :: i
        character(:), allocatable :: text

        text = name//'('//itoa(i)//')'
    end function indexed1

    pure function indexed2(name, i, j) result(text)
        character(*), intent(in) :: name
        integer, intent(in) :: i, j
        character(:), allocatable :: text

        text = name//'('//itoa(i)//', '//itoa(j)//')'
    end function indexed2

    !> Blank-separated words as strings: words('r th ph') is
    !> [str('r'), str('th'), str('ph')].
    function words(text) result(list)
        character(*), intent(in) :: text
        type(str_t), allocatable :: list(:)
        integer :: first, last

        allocate (list(0))
        last = 0
        do
            first = verify(text(last + 1:), ' ')
            if (first == 0) exit
            first = last + first
            last = index(text(first:)//' ', ' ') + first - 2
            list = [list, str(text(first:last))]
        end do
    end function words

end module fortsym_string
