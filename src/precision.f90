!
!////////////////////////////////////////////////////////////////////////////////
!
!     precision
!     ---------
!
!     Kind parameters, selected by the range they must hold rather than by the
!     compiler's defaults. 'wp' is the working precision for the whole library.
!
!////////////////////////////////////////////////////////////////////////////////
!
module precision

    implicit none

    ! Public Declarations:
    public

    ! Public Parameters:

    ! Kinds for specified integer ranges.
    integer, parameter :: i1 = selected_int_kind(2)  ! 1-byte
    integer, parameter :: i2 = selected_int_kind(4)  ! 2-byte
    integer, parameter :: i4 = selected_int_kind(9)  ! 4-byte
    integer, parameter :: i8 = selected_int_kind(18) ! 8-byte (Morton keys: 3x21 bits)

    ! Kinds for specified real precisions.
    integer, parameter :: r4 = selected_real_kind(6,30)   ! 6 digits
    integer, parameter :: r8 = selected_real_kind(12,30)  ! 12 digits

    ! System default real kinds.
    integer, parameter :: rs = kind(0.)    ! real single precision
    integer, parameter :: rd = kind(0.d0)  ! real double precision

    ! Kind for working real precision.
    integer, parameter :: wp = rd

end module precision

