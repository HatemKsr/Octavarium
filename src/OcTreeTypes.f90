!
!////////////////////////////////////////////////////////////////////////////////
!
!     OcTreeTypes
!     -----------
!
!     Derived type definitions for the octree and quadtree mesh library. All
!     types are public so they can be shared across modules.
!
!     Child numbering
!     ---------------
!     A child carries its position in field 'pos', 1 to 8, one per octant of
!     the parent. The compass name covers x and y only, so it repeats between
!     the two faces: SW is position 1 at the bottom and 5 at the top.
!
!               bottom, z = Zq(1)          top, z = Zq(2)
!
!               +------+------+            +------+------+
!               |  4   |  3   |            |  8   |  7   |
!               |  NW  |  NE  |            |  NW  |  NE  |
!     y         +------+------+            +------+------+
!     ^         |  1   |  2   |            |  5   |  6   |
!     |         |  SW  |  SE  |            |  SW  |  SE  |
!     +--> x    +------+------+            +------+------+
!
!     This is NOT Morton, z-curve, order. The permutation from pos to Morton
!     octant digit is (0,1,3,2,4,5,7,6), see MortonModule.
!
!     Direction codes
!     ---------------
!     Used by the neighbour and balance routines:
!
!         N=1 (+y)   S=2 (-y)   E=3 (+x)   W=4 (-x)   Y=5   Z=6, vertical pair
!
!////////////////////////////////////////////////////////////////////////////////
!
module OcTreeTypes

    use precision, only: &
    ! Imported Parameters:
    wp, i8

    implicit none

    ! Parameters
    integer, parameter :: Number_Children   = 8
    integer, parameter :: Number_Siblings = Number_Children - 1

    ! Singly-linked list node for inner points of a quad cell
    type :: innerpoints
        integer :: indexpoint
        type(innerpoints), pointer :: next => null()
    end type innerpoints

    ! Node of the dynamic octree (used during tree construction)
    type :: dynamicquadtreenode
        real(wp) :: Xq(2)                                ! Xq = [Xmin, Xmax]
        real(wp) :: Yq(2)                                ! Yq = [Ymin, Ymax]
        real(wp) :: Zq(2)                                ! Zq = [Zmin, Zmax]
        integer  :: numpoints                            ! total number of nodes in this cell
        integer  :: level                                ! depth level within the tree
        integer  :: pos                                  ! position within the parent quad
        integer  :: iquad                                ! quad index
        integer  :: fquad                                ! parent quad index
        type(dynamicquadtreenode), pointer :: father => null()
        type(dynamicquadtreenode), pointer :: child(:) => null()
        type(innerpoints),         pointer :: points => null()
        integer :: Element_ID       = -1
        integer :: forest_id = 0
        integer :: face(6,6,2) = 0
        integer :: Mortar_Type(6)  = 0
        integer :: Corner_Node_ID(8)  = 0
        ! integer anchor (lower-front-left corner) on the virtual grid of
        ! 2^MAX_TREE_DEPTH cells per direction; input to the Morton key
        ! (see MortonModule)
        integer(i8) :: ix = 0_i8
        integer(i8) :: iy = 0_i8
        integer(i8) :: iz = 0_i8
    end type dynamicquadtreenode

    ! Pointer wrapper: Fortran forbids arrays of pointers, so leaf arrays
    ! are arrays of leaf_ref.
    type :: leaf_ref
        type(dynamicquadtreenode), pointer :: p => null()
    end type leaf_ref

    ! Single tree within the forest.
    ! leaves(1:numberofleaves) holds the leaf cells in depth-first order
    ! (contiguous storage: index loops instead of pointer chasing, ready
    ! for OpenMP and Morton-key partitioning).
    type :: tree
        type(dynamicquadtreenode), pointer :: root         => null()
        integer :: index_tree    = 0
        integer :: numberofquads = 0
        integer :: numberofleaves = 0
        integer :: maxlevel      = 0
        type(leaf_ref), allocatable :: leaves(:)
    end type tree

    ! Collection of trees forming the full octree
    type :: forest
        type(tree), pointer :: tree(:)
        integer :: numberoftrees
        integer, pointer :: connectivity(:,:,:)
        integer :: Number_Nodes
        integer :: Number_Faces
        integer :: Number_Faces_HDF5
        ! Mortar face tallies from get_faces_connection, kept for the
        ! end-of-run summary: Number_MasterFaces = big (master) mortar faces,
        ! Number_SlaveFaces = small (slave) mortar faces (4 per master).
        integer :: Number_MasterFaces = 0
        integer :: Number_SlaveFaces  = 0
        integer :: Grid_N
        integer :: Grid_M
        integer :: Grid_O
        integer :: Number_Elements
        real(wp), allocatable :: Nodes(:,:)
        integer :: Number_UniqueNodes
        ! Forest-grid frame (see get_forest): grid indices (j*, i*, el*) of
        ! the MASTER tree (the one holding the geometry). Tree (el,i,j)
        ! sits at offset
        !   ( j - jstar, i - istar, el - elstar )
        ! in root-side units, shared by placement and global corner
        ! numbering. Defaults give a single tree.
        integer :: jstar  = 1
        integer :: istar  = 1
        integer :: elstar = 1
        ! Linear index of the master tree, for the stages that must single it
        ! out from the extension trees.
        integer :: master_tree = 1
        ! .true. if this forest came from load_forest_checkpoint: its leaves
        ! are standalone allocations, so Delete_forest must free them
        ! individually (no recursive Delete_quadtree(root) descent).
        logical :: from_checkpoint = .false.
    end type forest

end module OcTreeTypes
