!
!////////////////////////////////////////////////////////////////////////////////
!
!     utilities
!     ---------
!
!     Small shared helpers: error reporting, free unit lookup, a few vector
!     and determinant routines, string handling.
!
!////////////////////////////////////////////////////////////////////////////////
!
module utilities

    use precision, only: &
    ! Imported Parameters:
    wp

    implicit none

    ! Private Parameters:
    character(*), parameter, private :: MODname ='utilities'

    ! Public Declarations:
    public::                &
        reporterror,        &
        freeunit,           &
        AreEqual,           &
        det2,               &
        det3,               &
        det,                &
        vector_product,     &
        norm,               &
        uppercase,          &
        lowercase,          &
        isdigit,            &
        isnumbermark,       &
        removeblanks,       &
        strcat,             &
        numberofreals

    interface det
        module procedure det23
    end interface

    private :: det23

contains

! Prints the message and stops the run.
subroutine reporterror(error)
    character(len=*), intent(in) :: error

    write(*, *) 'ERROR: ', error
    stop 'Program terminated by reporterror.'

end subroutine reporterror

! First unit number in 10..100 not already open.
function freeunit() result(unit)
    integer :: unit
    integer :: i
    logical :: logic
    ! scan the whole range each call: a saved starting point would eventually
    ! exhaust it, since closed units become reusable

    do i=10,100
        inquire(i, opened=logic)
        if (.not.logic) exit
    end do
    unit = i

end function freeunit

! ---------------------------------------------------------------------------
! AreEqual
!
! True when a and b are equal to within rounding.
! ---------------------------------------------------------------------------
function AreEqual(a,b) result(equal)
    real(wp), intent(in) :: a
    real(wp), intent(in) :: b
    ! Result:
    logical :: equal
    real(wp) :: eps

    eps = epsilon(1.0_wp)

    equal = .false.
    if ((a == 0.0_wp) .or. (b == 0.0_wp)) then

        if (abs(a-b) < eps) equal = .true.

    else

        if ((abs(a-b) < eps*abs(a)) .or. (abs(a-b) < eps*abs(b))) equal = .true.

    end if

end function AreEqual

! 2x2 determinant of the rows u and v.
function det2(u, v) result(det)
    real(wp), intent(in) :: u(:)
    real(wp), intent(in) :: v(:)
    real(wp) :: det

    det = u(1)*v(2) - u(2)*v(1)

end function det2

! 3x3 determinant, expanded along the first row.
function det3(u, v, w) result(det)
    real(wp), intent(in) :: u(:)
    real(wp), intent(in) :: v(:)
    real(wp), intent(in) :: w(:)
    real(wp) :: det

    det = u(1)*det2(v(2:3), w(2:3))
    det = det - u(2)*det2(v(1:3:2), w(1:3:2))
    det = det + u(3)*det2(v(1:2), w(1:2))

end function det3

! Determinant of a 2x2 or 3x3 matrix, by size.
function det23(A) result(det)
    real(wp), intent(in) :: A(:,:)
    ! Result:
    real(wp) :: det

    select case (size(A,1))
    case(2)
        det = det2(A(1,:), A(2,:))
    case(3)
        det = det3(A(1,:), A(2,:), A(3,:))
    end select

end function det23

! Cross product of two 3-vectors.
pure funCTIOn vector_product(u, v) result(w)
    real(wp), intent(in) :: u(3)
    real(wp), intent(in) :: v(3)
    real(wp)             :: w(3)

    w = [u(2)*v(3) - u(3)*v(2),   &
         u(3)*v(1) - u(1)*v(3),   &
         u(1)*v(2) - u(2)*v(1)]

end function vector_product

! Euclidean norm.
function norm(v)
    real(wp), intent(in) :: v(:)
    ! Result:
    real(wp) :: norm

    norm = sqrt(dot_product(v,v))

end function norm

! Copy of the string with a..z mapped to A..Z.
pure function uppercase(string) result(newstring)
    character(*), intent(in)   :: string
    ! Result:
    character(len=len(string)) :: newstring
    integer :: i

    newstring = string

    do i = 1, len_trim(string)
        select case(string(i:i))
        case("a":"z")
            newstring(i:i) = char(ichar(string(i:i))-32)
        end select
    end do

end function uppercase

! Copy of the string with A..Z mapped to a..z.
function lowercase(string) result(newstring)
    character(*), intent(in)   :: string
    ! Result:
    character(len=len(string)) :: newstring
    integer :: i

    newstring = string

    do i = 1, len_trim(string)
        select case(string(i:i))
        case("A":"Z")
            newstring(i:i) = char(ichar(string(i:i))+32)
        end select
    end do

end function lowercase

! True for the characters 0 to 9.
function isdigit(char) result(status)
    character(len=1), intent(in) :: char
    ! Result:
    logical :: status

    status = .false.

    select case(char)
    case("0":"9")
        status = .true.
    end select

end function isdigit

! True for a digit, a sign or a decimal point.
function isnumbermark(char) result(status)
    character(len=1), intent(in) :: char
    ! Result:
    logical :: status

    status = .false.

    select case(char)
    case("0":"9", "+", "-", ".")
        status = .true.
    end select

end function isnumbermark

! Copy of the string with every blank dropped.
function removeblanks(string) result(newstring)
    character(*), intent(in)   :: string
    ! Result:
    character(len=len(string)) :: newstring
    integer :: i
    integer :: j

    newstring = " "

    j = 0
    do i=1,len_trim(string)
        if (string(i:i) /= " ") then
            j = j+1
            newstring(j:j) = string(i:i)
        end if
    end do

end function removeblanks

! Concatenation of two strings, each left-adjusted.
function strcat(stringleft, stringright) result(newstring)
    character(*), intent(in) :: stringleft
    character(*), intent(in) :: stringright
    ! Result:
    character(len=len_trim(stringleft)+len_trim(stringright)) :: newstring

    integer :: len1
    integer :: len2

    newstring = " "

    len1 = len_trim(stringleft)
    len2 = len_trim(stringright)

    newstring(1:len1) = adjustl(stringleft)
    newstring(len1+1:len1+len2) = adjustl(stringright)

end function strcat

! Counts the decimal points, hence the reals, in a string.
function numberofreals(string) result(number)
    character(*), intent(in) :: string
    ! Result:
    integer :: number
    
    integer :: i1
    integer :: i2

    number = 0
    i1 = 1
    i2 = 0
    do
        i2 = index(string(i1:), '.', back=.false.)
        if (i2 == 0) exit
        i1 = i1 + i2 + 1
        number = number + 1
    end do

end function numberofreals

end module utilities
