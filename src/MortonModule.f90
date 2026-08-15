!
!////////////////////////////////////////////////////////////////////////////////
!
!     MortonModule
!     ------------
!
!     Morton (z-order) support for the octree.
!
!     Every node carries an integer anchor (ix,iy,iz): the coordinates of its
!     lower-front-left corner on a virtual grid of 2^MAX_TREE_DEPTH cells per
!     direction spanning the root cube. Anchors are exact, no floating point,
!     so the keys derived from them are exact too.
!
!     A node at level L (root = 1) has side 2^(MAX_TREE_DEPTH - L + 1) anchor
!     units; its children add child_offset_* times half that side.
!
!     morton_encode interleaves the anchor bits, x lowest, into one integer(i8)
!     key. Sorting leaves by key walks them along the z-curve, which is the
!     ordering used for cache-friendly element numbering and for partitioning.
!
!     The library's corner numbering is not Morton order: see OcTreeTypes.
!     pos_to_octant maps a corner position to its Morton digit, x + 2y + 4z.
!
!////////////////////////////////////////////////////////////////////////////////
!
module MortonModule

    use precision, only: &
    ! Imported Parameters:
    i8

    implicit none

    private
    public :: MAX_TREE_DEPTH
    public :: child_offset_x, child_offset_y, child_offset_z
    public :: pos_to_octant
    public :: morton_encode, morton_decode

    ! Depth of the virtual anchor grid: 3*21 = 63 bits fit in integer(i8).
    ! Also the maximum refinement level the anchors can represent.
    integer, parameter :: MAX_TREE_DEPTH = 21

    ! Anchor offset (0/1, in units of the child side) of corner position p.
    integer, parameter :: child_offset_x(8) = [0, 1, 1, 0, 0, 1, 1, 0]
    integer, parameter :: child_offset_y(8) = [0, 0, 1, 1, 0, 0, 1, 1]
    integer, parameter :: child_offset_z(8) = [0, 0, 0, 0, 1, 1, 1, 1]

    ! Corner position (1..8) -> Morton octant digit (0..7).
    integer, parameter :: pos_to_octant(8) = [0, 1, 3, 2, 4, 5, 7, 6]

contains

! ---------------------------------------------------------------------------
! morton_encode
!
! Interleaves the low MAX_TREE_DEPTH bits of the anchor coordinates into a
! Morton key: bit 3b of the key is bit b of ix, 3b+1 of iy, 3b+2 of iz.
! ---------------------------------------------------------------------------
    pure function morton_encode(ix, iy, iz) result(key)
        integer(i8), intent(in) :: ix, iy, iz
        integer(i8)             :: key
        integer :: b

        key = 0_i8
        do b = 0, MAX_TREE_DEPTH-1
            key = ior(key, ishft(iand(ishft(ix, -b), 1_i8), 3*b    ))
            key = ior(key, ishft(iand(ishft(iy, -b), 1_i8), 3*b + 1))
            key = ior(key, ishft(iand(ishft(iz, -b), 1_i8), 3*b + 2))
        end do
    end function morton_encode

! ---------------------------------------------------------------------------
! morton_decode
!
! Inverse of morton_encode: de-interleaves a key back into anchor
! coordinates.
! ---------------------------------------------------------------------------
    pure subroutine morton_decode(key, ix, iy, iz)
        integer(i8), intent(in)  :: key
        integer(i8), intent(out) :: ix, iy, iz
        integer :: b

        ix = 0_i8
        iy = 0_i8
        iz = 0_i8
        do b = 0, MAX_TREE_DEPTH-1
            ix = ior(ix, ishft(iand(ishft(key, -(3*b    )), 1_i8), b))
            iy = ior(iy, ishft(iand(ishft(key, -(3*b + 1)), 1_i8), b))
            iz = ior(iz, ishft(iand(ishft(key, -(3*b + 2)), 1_i8), b))
        end do
    end subroutine morton_decode

end module MortonModule
