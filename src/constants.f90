!
!////////////////////////////////////////////////////////////////////////////////
!
!     constants
!     ---------
!
!     Named constants shared across the library: the problem dimension, the
!     standard character length, sentinel values, and pi.
!
!////////////////////////////////////////////////////////////////////////////////
!
module constants

    use precision, only: &
    ! Imported Parameters:
    wp

    implicit none

    ! Private Declarations:
    ! Private Parameters:
    private :: wp

    ! Public Declarations:
    public

    ! Public Parameters:

    ! Big constants. These are less than huge so that we have some room for
    ! comparisons and other arithmetic without overflowing.
    integer, parameter  :: I_ZERO = 0
    integer, parameter  :: BIG_INTEGER = huge(I_ZERO)/16
    real(wp), parameter :: R_ZERO = 0.0
    real(wp), parameter :: BIG_REAL = huge(R_ZERO)/16.0

    ! Problem dimension
    integer, parameter :: DIM = 3

    ! Frequently used character length constant.
    integer, parameter :: LENGTH = 380

    ! Sentinel for "no such index".
    integer, parameter :: NULL_ID = -1

    ! Frequently used universal constants.
    real(wp), parameter :: PI = acos(-1.0_wp)

    ! Vertex counts of the surface facet types the STL reader recognises.
    integer, parameter :: no_of_triangle_vertex = 3
    integer, parameter :: no_of_quadrilateral_vertex = 4


end module constants
