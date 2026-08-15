!
!////////////////////////////////////////////////////////////////////////////////
!
!     GridDataClass
!     -------------
!
!     The surface triangulation passed between the STL reader, the refinement
!     stages and the octree build: nodes, plus triangles holding a facet normal
!     and three node indices.
!
!////////////////////////////////////////////////////////////////////////////////
!
module GridDataClass

    ! Imported Parameters:
    use precision, only:     &
    wp

    ! Imported constants
    use constants

    implicit none

!   Global Type Definitions:
    type element_type
        real(wp) :: normal(DIM)
        integer  :: vertex(no_of_triangle_vertex)
    end type element_type

    type grid_type
        integer :: no_of_nodes
        integer :: no_of_elements
        real(wp), allocatable           :: points(:,:)
        type(element_type), allocatable :: elements(:)
    end type grid_type

end module GridDataClass

