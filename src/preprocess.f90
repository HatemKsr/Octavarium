!
!////////////////////////////////////////////////////////////////////////////////
!
!     preprocess
!     ----------
!
!     Duplicate-point removal for the raw STL vertex stream, through a
!     throwaway octree: a point is compared only against its own leaf, so
!     O(N log N) instead of O(N^2). Unrelated to the mesh octree in
!     OcTreeMeshModule, this one is built and freed inside clipRepetitions.
!
!////////////////////////////////////////////////////////////////////////////////
!
module preprocess

    use precision, only:               &
!   Imported Parameters:
    wp

    use constants, only:               &
!   Imported Parameters:
    LENGTH,                            &
    DIM

    use utilities, only:               &
!   Imported Procedures:
    reporterror

    implicit none

    ! Private Declarations:
    private

    ! Private Parameters:
    character(*), parameter :: MODname = 'PreProcess'

    ! Private Parameters:
    integer, parameter :: Number_Children = 8
    integer, parameter :: Number_Siblings = Number_Children - 1

    ! private types:
    type :: pointnode
        integer :: indexpoint                                   ! index into the points(:,:) array
        type(pointnode), pointer :: next => null()
    end type pointnode

    type :: dynamicoctreenode
        real(wp), dimension(DIM) :: Xq
        real(wp), dimension(DIM) :: Yq
        real(wp), dimension(DIM) :: Zq
        integer :: numpoints                                    ! number of points held by this quad
        integer :: level                                        ! depth level within the tree
        integer :: pos                                          ! position within the parent quad (1..8)
        integer :: iquad                                        ! quad index
        integer :: fquad                                        ! parent quad index
        type(dynamicoctreenode), pointer :: father => null()
        type(dynamicoctreenode), pointer :: child(:) => null()
        type(pointnode), pointer  :: points => null()
    end type dynamicoctreenode

    ! Local Procedures:
    private ::                  &
        get_firstquad,          &
        get_position,           &
        quadisfull,             &
        addpoint,               &
        generate_children,        &
        get_quadgeometry,       &
        movepoints,             &
        removepoints,           &
        isrepeatedpoint

    ! Public Procedures:
    public ::             &
        clipRepetitions

contains

! ---------------------------------------------------------------------------
! clipRepetitions
!
! Removes duplicate points via an auxiliary octree: each point is looked up
! only against the points of the leaf it falls into, O(N log N) instead of
! the naive O(N^2) all-pairs comparison.
! ---------------------------------------------------------------------------
subroutine clipRepetitions(points, clippedPoints, indexpoints)
    ! =========================
    ! Arguments
    ! =========================
    real(wp), intent(in), target :: points(:,:)
    real(wp), pointer            :: clippedPoints(:,:)
    integer, intent(out)         :: indexpoints(:)
    ! =========================
    ! Local variables
    ! =========================
    ! Local pointers:
    type(dynamicoctreenode), pointer :: root => null()
    type(dynamicoctreenode), pointer :: current => null()
    integer :: Max_Points_Per_Octant
    integer, parameter :: max_split_level = 32   ! split-loop depth guard
    integer*8 :: nsinglepoints
    integer :: npoints
    integer :: ipoint
    integer :: ippoint
    integer :: isinglepoint
    integer :: pos
    integer :: i
    integer :: ierr
    logical :: isrepeated
    ! linked list of unique points (stores the global point index)
    type(pointnode), pointer :: head_singlenode => null()
    type(pointnode), pointer :: current_singlenode => null()
    ! Bucket size of this dedup tree only, NOT settings.ini's
    ! max_points_per_octant, which shapes the output mesh.

    Max_Points_Per_Octant = 100

    indexpoints = 0

    allocate(head_singlenode)
    current_singlenode => head_singlenode

    allocate(root)
    current => root
    call get_firstquad(points, current)

    nsinglepoints = 0
    ipoint = 0

    npoints = size(points, dim=1)
    do ippoint=1,npoints

        ipoint = ipoint + 1

        current => root
        do
            pos = get_position(current, points, ipoint)

            if (pos == 0) then
                call reporterror(MODname//': get_octree reports: &
                                    &point position not found.')
            end if

            if (.not.associated(current%child)) exit
            current => current%child(pos)
        end do

        call isrepeatedpoint(points, ipoint, current, isrepeated, isinglepoint)

        if (isrepeated) then
            indexpoints(ippoint) = indexpoints(isinglepoint)
            cycle
        else
            nsinglepoints = nsinglepoints + 1
            indexpoints(ippoint) = nsinglepoints
            current_singlenode%indexpoint = ipoint
            allocate(current_singlenode%next)
            current_singlenode => current_singlenode%next
        end if

        do
            if (.not.quadisfull(current, Max_Points_Per_Octant)) exit
            ! at ulp scale the child boxes stop shrinking, so two points
            ! closer than one ulp would never separate and the split would
            ! not terminate
            if (current%level >= max_split_level) exit
            call generate_children(current)
            call movepoints(current, points, Max_Points_Per_Octant)
            call removepoints(current)
            current => current%child(pos)
            pos = get_position(current, points, ipoint)
        end do

        call addpoint(current, ipoint)
    end do

    allocate(clippedPoints(nsinglepoints,DIM), stat=ierr)
    if (ierr /= 0) then
        call reporterror(MODname//': clipRepetitions reports: &
                 &Unsuccessful allocation of clippedPoints.')
    end if

    ! dump the unique points out, freeing the list as we go
    do i=1,nsinglepoints
        current_singlenode => head_singlenode
        clippedpoints(i,:) = points(current_singlenode%indexpoint,:)
        head_singlenode => current_singlenode%next
        deallocate(current_singlenode)
    end do
    ! free the extra empty tail node always allocated at end of loop
    if (associated(head_singlenode)) deallocate(head_singlenode)

    ! i0, not i5: upsampled point clouds exceed 99999 points, which i5
    ! renders as "*****"
    write(*,'(a,i0)') "  Unique surface points: ", nsinglepoints

    call finalize_octree(root)

end subroutine clipRepetitions

! ---------------------------------------------------------------------------
! get_firstquad
!
! Root cell: the bounding box of the point cloud, padded out to a cube.
! ---------------------------------------------------------------------------
subroutine get_firstquad(points, self)
    ! =========================
    ! Arguments
    ! =========================
    real(wp), intent(in)             :: points(:,:)
    type(dynamicoctreenode), pointer :: self
    ! =========================
    ! Local variables
    ! =========================
    real(wp) :: dist_x       ! distance between X coordinates
    real(wp) :: dist_y       ! distance between Y coordinates
    real(wp) :: dist_z       ! distance between Z coordinates
    real(wp) :: maxdist      ! longest of the three extents
    real(wp) :: pad        ! padding that squares the box up into a cube
    real(wp) :: epsilon      ! outward margin, 1% of the longest extent
    real(wp) :: XYZmin(DIM)
    real(wp) :: XYZmax(DIM)

    XYZmin(:) = minval(points, dim=1)
    XYZmax(:) = maxval(points, dim=1)

    dist_x = XYZmax(1) - XYZmin(1)
    dist_y = XYZmax(2) - XYZmin(2)
    dist_z = XYZmax(3) - XYZmin(3)

    maxdist = max(dist_x, dist_y, dist_z)
    epsilon = 1e-2_wp*maxdist

    if (maxdist == dist_x) then

        self%Xq(1) = XYZmin(1) - epsilon
        self%Xq(2) = XYZmax(1) + epsilon

        pad = (dist_x - dist_y)/2.0_wp
        self%Yq(1) = XYZmin(2) - pad - epsilon
        self%Yq(2) = XYZmax(2) + pad + epsilon

        pad = (dist_x - dist_z)/2.0_wp
        self%Zq(1) = XYZmin(3) - pad - epsilon
        self%Zq(2) = XYZmax(3) + pad + epsilon

    else if (maxdist == dist_y) then

        pad = (dist_y - dist_x)/2.0_wp
        self%Xq(1) = XYZmin(1) - pad - epsilon
        self%Xq(2) = XYZmax(1) + pad + epsilon

        self%Yq(1) = XYZmin(2) - epsilon
        self%Yq(2) = XYZmax(2) + epsilon

        pad = (dist_y - dist_z)/2.0_wp
        self%Zq(1) = XYZmin(3) - pad - epsilon
        self%Zq(2) = XYZmax(3) + pad + epsilon

    else if (maxdist == dist_z) then

        pad = (dist_z - dist_x)/2.0_wp
        self%Xq(1) = XYZmin(1) - pad - epsilon
        self%Xq(2) = XYZmax(1) + pad + epsilon

        pad = (dist_z - dist_y)/2.0_wp
        self%Yq(1) = XYZmin(2) - pad - epsilon
        self%Yq(2) = XYZmax(2) + pad + epsilon

        self%Zq(1) = XYZmin(3) - epsilon
        self%Zq(2) = XYZmax(3) + epsilon

    end if

    self%fquad = 0
    self%level = 1
    self%numpoints = 0

end subroutine get_firstquad

! ---------------------------------------------------------------------------
! get_position
!
! Which of the eight octants the point falls in. Bottom 1=SW 2=SE 3=NE 4=NW,
! top the same at 5..8. Ties go to the lower side on every axis.
!
! Takes the point's global index, not a pointer into 'points': passing the
! array and an alias into one of its rows as separate non-TARGET dummies is
! undefined. A second violation of the same class remains in this file, so
! -fno-tree-sra stays in the makefiles.
! ---------------------------------------------------------------------------
function get_position(node, points, query_ipoint) result(pos)
    ! =========================
    ! Arguments
    ! =========================
    type(dynamicoctreenode), pointer :: node
    real(wp), intent(in), target     :: points(:,:)
    integer, intent(in)              :: query_ipoint
    integer                          :: pos
    ! =========================
    ! Local variables
    ! =========================
    ! local scalars
    real(wp) :: X_central
    real(wp) :: Y_central
    real(wp) :: Z_central
    ! local arrays
    real(wp), pointer :: point(:)

    point => points(query_ipoint,:)

    X_central = sum(node%Xq)*0.5_wp
    Y_central = sum(node%Yq)*0.5_wp
    Z_central = sum(node%Zq)*0.5_wp

    if (point(3) <= Z_central) then
        if (point(1) <= X_central) then
            if (point(2) <= Y_central) then
                pos = 1
            else
                pos = 4
            end if
        else
            if (point(2) <= Y_central) then
                pos = 2
            else
                pos = 3
            end if
        end if
    else
        if (point(1) <= X_central) then
            if (point(2) <= Y_central) then
                pos = 5
            else
                pos = 8
            end if
        else
            if (point(2) <= Y_central) then
                pos = 6
            else
                pos = 7
            end if
        end if
    end if

end function get_position

! ---------------------------------------------------------------------------
! isrepeatedpoint
!
! Does 'point' match, to machine epsilon, any point held by node? On a match
! isinglepoint returns the global index of the match.
!
! Takes the index rather than a pointer into 'points', same aliasing reason
! as get_position: gfortran miscompiled the aliased form from -O1, giving a
! nondeterministic duplicate count.
! ---------------------------------------------------------------------------
subroutine isrepeatedpoint(points, query_ipoint, node, isrepeated, isinglepoint)
    ! =========================
    ! Arguments
    ! =========================
    real(wp), intent(in), target     :: points(:,:)
    integer, intent(in)              :: query_ipoint
    type(dynamicoctreenode), pointer :: node
    logical                          :: isrepeated
    integer, intent(out)             :: isinglepoint
    ! =========================
    ! Local variables
    ! =========================
    type(pointnode), pointer :: current
    real(wp) :: eps
    integer  :: i
    integer  :: j
    integer  :: ipoint
    logical  :: coordrepeated
    real(wp), pointer :: point(:) => null()
    real(wp), pointer :: nodepoint(:) => null()

    eps = epsilon(0.0_wp)
    point => points(query_ipoint,:)

    isrepeated = .false.
    isinglepoint = 0
    if (node%numpoints == 0) return

     current => node%points
     do i=1,node%numpoints
        ipoint = current%indexpoint
        nodepoint => points(ipoint,:)

        coordrepeated = .true.
        do j=1,size(point)
            if (abs(point(j) - nodepoint(j)) > eps) then
                coordrepeated = .false.
                exit
            end if
        end do
        if (coordrepeated) then
            isinglepoint = ipoint
            exit
        end if
        current => current%next
     end do

    if (coordrepeated) isrepeated = .true.

end subroutine isrepeatedpoint

! True when the leaf holds its point quota.
function quadisfull(node, Max_Points_Per_Octant)
    type(dynamicoctreenode), pointer :: node
    integer, intent(in)              :: Max_Points_Per_Octant
    ! Result:
    logical :: quadisfull

    quadisfull = .false.
    if (node%numpoints >= Max_Points_Per_Octant) quadisfull = .true.

end function quadisfull

! Prepends a point index to the leaf's list.
subroutine addpoint(node, indexpoint)
    type(dynamicoctreenode), pointer :: node
    integer, intent(in)              :: indexpoint
    type(pointnode), pointer :: current
    integer :: i

    if (associated(node%points)) then
        current => node%points
        do i=1,node%numpoints-1
            current => current%next
        end do

        allocate(current%next)
        current => current%next
    else
        allocate(node%points)
        current => node%points
    end if

    current%indexpoint = indexpoint
    node%numpoints = node%numpoints + 1

end subroutine addpoint

! Splits a leaf into its eight children.
subroutine generate_children(node)
    type(dynamicoctreenode), pointer :: node
    type(dynamicoctreenode), pointer :: childnode
    integer :: ichild

    allocate(node%child(Number_Children))

    do ichild=1,Number_Children
        childnode => node%child(ichild)
        call get_quadgeometry(node, childnode, ichild)
        childnode%father => node
        childnode%fquad = node%iquad
        childnode%level = node%level + 1
        childnode%pos = ichild
        childnode%numpoints = 0
    end do

end subroutine generate_children

! ---------------------------------------------------------------------------
! get_quadgeometry
!
! Bounding box of child 'ichild' within its parent. Cells are cubes, so a
! single half-side 'delta' serves all three axes.
! ---------------------------------------------------------------------------
subroutine get_quadgeometry(node, childnode, ichild)
    ! =========================
    ! Arguments
    ! =========================
    type(dynamicoctreenode), pointer :: node
    type(dynamicoctreenode), pointer :: childnode
    integer, intent(in)              :: ichild
    ! =========================
    ! Local variables
    ! =========================
    integer  :: i
    real(wp) :: delta

    delta = (node%Xq(2)-node%Xq(1))*0.5_wp

    ! top children (5..8) share the x/y footprint of the bottom ones (1..4)
    if  (ichild  <= Number_Children/2) then
        i = ichild
    else
        i =  ichild - Number_Children/2
    end if

    childnode%Xq(1) = node%Xq(1) + delta*abs(mod(i,3) - 1)
    childnode%Xq(2) = childnode%Xq(1) + delta

    childnode%Yq(1) = node%Yq(1) + delta*(i/3)
    childnode%Yq(2) = childnode%Yq(1) + delta

    childnode%Zq(1) = node%Zq(1) + delta*(ichild/5)
    childnode%Zq(2) = childnode%Zq(1) + delta

end subroutine get_quadgeometry

! Pushes the parent's points down into the children.
subroutine movepoints(node, points, Max_Points_Per_Octant)
    ! =========================
    ! Arguments
    ! =========================
    type(dynamicoctreenode), pointer :: node
    real(wp), intent(in), target     :: points(:,:)
    integer, intent(in)              :: Max_Points_Per_Octant
    ! =========================
    ! Local variables
    ! =========================
    ! local pointer:
    type(pointnode), pointer :: currentpoint => null()
    type(dynamicoctreenode), pointer :: childnode
    integer :: i
    integer :: ipoint
    integer :: pos

    currentpoint => node%points
    do i=1,Max_Points_Per_Octant
        ipoint = currentpoint%indexpoint

        pos = get_position(node, points, ipoint)
        childnode => node%child(pos)
        call addpoint(childnode, ipoint)
        currentpoint => currentpoint%next
    end do
    node%numpoints = 0

end subroutine movepoints

! Frees the leaf's point list.
subroutine removepoints(node)
    type(dynamicoctreenode), pointer :: node
    ! Local pointers:
    type(pointnode), pointer :: current => null()

    current => node%points
    do while (associated(current))
        node%points => current%next
        deallocate(current)
        current => node%points
    end do
    node%numpoints = 0

end subroutine removepoints

! Frees the whole dedup octree, roots and nodes alike.
subroutine finalize_octree(head)
    type(dynamicoctreenode), pointer :: head
    ! Local pointers:
    type(dynamicoctreenode), pointer :: current => null()

	current => head
	call finalize_quad(current)
	deallocate(head)

end subroutine finalize_octree

! Frees a node and everything below it.
recursive subroutine finalize_quad(current)
    type(dynamicoctreenode), pointer :: current
    integer :: i
    type(dynamicoctreenode), pointer :: child_ptr

    if (associated(current%child)) then

        do i = 1, Number_Children
            child_ptr => current%child(i)
            call finalize_quad(child_ptr)
        end do
        deallocate(current%child)
        nullify(current%child)

    end if

    ! free the point list whenever it exists, regardless of numpoints
    ! bookkeeping or leaf status, so no branch can leak it
    if (associated(current%points)) call removepoints(current)

end subroutine finalize_quad

end module preprocess
