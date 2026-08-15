!
!////////////////////////////////////////////////////////////////////////////////
!
!     OcTreeMeshModule
!     ----------------
!
!     Octree/quadtree construction, balancing, neighbour finding, and mesh
!     extraction algorithms.  Types are defined in OcTreeTypes; I/O routines
!     live in OcTreeMeshIO.
!
!////////////////////////////////////////////////////////////////////////////////
!
module OcTreeMeshModule

    use precision, only: &
    ! Imported Parameters:
    wp, i8

    use utilities, only: &
    ! Imported Procedures:
    reporterror,        &
    freeunit

    use MortonModule, only: &
    ! Imported Parameters:
    MAX_TREE_DEPTH,         &
    child_offset_x,         &
    child_offset_y,         &
    child_offset_z,         &
    ! Imported Procedures:
    morton_encode

    use constants

    use preprocess

    use GridDataClass, only: &
    ! Imported Types:
    element_type

    use GeomTestsModule, only: &
    ! Imported Procedures:
    tri_box_overlap

    use OcTreeTypes
    use OcTreeMeshIO
    use MeshCheckpoint, only: &
    save_forest_checkpoint,   &
    load_forest_checkpoint
    use setup, only: config_type

    implicit none

    ! All module entities are private unless explicitly made public below.
    private

    character(*), parameter :: MODname = 'OcTreeMeshModule'

    ! Children of a cell lying on face 'dir' (N/S/E/W/Y/Z = 1..6), in the
    ! traversal order expected by get_faces_connection. Shared by the
    ! neighbour descent (neighbours_smaller_size) and the cross-tree probe
    ! (get_neighbors).
    integer, parameter :: face_children(4,6) = reshape( [ &
        1, 2, 5, 6,   & ! N
        4, 3, 8, 7,   & ! S
        1, 4, 5, 8,   & ! E
        2, 3, 6, 7,   & ! W
        1, 2, 4, 3,   & ! Y
        5, 6, 8, 7 ], & ! Z
        [4,6] )

    ! Public Procedures:
    public :: GenerateOcTreeMesh

contains

! ---------------------------------------------------------------------------
! GenerateOcTreeMesh
!
! Public entry point: builds the octree mesh for a surface point cloud and
! writes it out. A thin wrapper over get_quadtree, which does the work.
! ---------------------------------------------------------------------------
subroutine GenerateOcTreeMesh(points, octmeshfilename, cfg, morton_ordering, &
                              curvature_deg, elements)
    ! =========================
    ! Arguments
    ! =========================
    real(wp), intent(in)     :: points(:,:)
    character(*), intent(in) :: octmeshfilename
    type(config_type), intent(in) :: cfg
    logical, intent(in), optional :: morton_ordering
                            ! .true.  -> element IDs follow the Morton z-curve
                            ! .false. -> creation order (default)
    real(wp), intent(in), optional :: curvature_deg(:)
                            ! per-point curvature estimate (degrees), same
                            ! indexing as 'points'; see get_quadtree and
                            ! CurvatureModule. Absent => curvature-based
                            ! refinement is fully disabled, identical to
                            ! the pre-curvature behaviour.
    type(element_type), intent(in), optional :: elements(:)
                            ! STL triangles (vertex indices into 'points');
                            ! required by the intersection-driven
                            ! refinement. Absent => it is fully disabled,
                            ! whatever cfg says (reload path).
    logical :: use_morton

    use_morton = .false.
    if (present(morton_ordering)) use_morton = morton_ordering

    call get_quadtree(points, use_morton, octmeshfilename, cfg, curvature_deg, elements)

end subroutine GenerateOcTreeMesh

! ---------------------------------------------------------------------------
! get_quadtree
!
! The whole pipeline: insert points, wrap the tree in a forest, refine,
! balance 2:1, linearize, number, write. Under cfg%reload_mesh none of it
! runs and the forest comes from a checkpoint.
! ---------------------------------------------------------------------------
subroutine get_quadtree(points, morton_ordering, octmeshfilename, cfg, &
                        curvature_deg, elements)
    ! =========================
    ! Arguments
    ! =========================
    real(wp), intent(in), target  :: points(:,:)
    logical, intent(in)           :: morton_ordering
    character(*), intent(in)      :: octmeshfilename
    type(config_type), intent(in) :: cfg
    real(wp), intent(in), optional :: curvature_deg(:)
    type(element_type), intent(in), optional :: elements(:)
    ! Local pointers:
    type(dynamicquadtreenode), pointer :: root => null()
    type(dynamicquadtreenode), pointer :: current => null()
    real(wp), pointer                  :: point(:) => null()
    type(forest), pointer :: my_forest
    integer :: Max_Points_Per_Octant
    integer :: numquads
    integer :: maxlevel
    integer :: no_of_points
    integer :: ipoint
    integer :: pos
    integer :: itree
    integer :: gridN, gridM, gridO
    integer :: jstar, istar, elstar
    logical :: curvature_on
    real(wp) :: ex, ey, ez

    if (cfg%reload_mesh) then
        print '(a,a)', '  Reloading mesh checkpoint: ', trim(cfg%mesh_checkpoint_Filename)
        call load_forest_checkpoint(my_forest, cfg%mesh_checkpoint_Filename)
        ! the construction path sets maxlevel as it refines, this one must not
        ! leave it undefined for the summary
        maxlevel = get_max_level(my_forest)
        print '(a)', '  ...done, mesh rebuilt from the checkpoint.'
    else
        Max_Points_Per_Octant = cfg%max_points_per_octant
        curvature_on = present(curvature_deg)

        allocate(root)
        call get_firstquad(points, root, numquads)
        maxlevel = root%level

        ! Insert every point, splitting any leaf over Max_Points_Per_Octant.
        ! curvature_deg adds a second criterion further down.
        no_of_points = size(points, dim=1)
        do ipoint = 1, no_of_points

            point => points(ipoint,:)

            current => root
            do
                pos = get_position(current, point)
                if (.not.associated(current%child)) exit
                current => current%child(pos)
            end do

            do
                if (.not.quadisfull(current, Max_Points_Per_Octant)) exit
                ! below the floor a point pair is sampling noise, not geometry
                if (cfg%density_min_cell_size > 0.0_wp) then
                    ex = current%Xq(2) - current%Xq(1)
                    ey = current%Yq(2) - current%Yq(1)
                    ez = current%Zq(2) - current%Zq(1)
                    if (max(ex, ey, ez) <= cfg%density_min_cell_size) exit
                end if
                ! two points inside one Morton grid cell can never separate
                if (current%level >= MAX_TREE_DEPTH) exit
                call generate_children(current, numquads)
                call movepoints(current, points, Max_Points_Per_Octant)
                call removepoints(current)
                current => current%child(pos)
                pos = get_position(current, point)
                if (current%level > maxlevel) maxlevel = current%level
            end do

            ! Curvature: keep splitting by cell size alone, past the point
            ! count.
            if (curvature_on) then
                if (curvature_deg(ipoint) >= cfg%curvature_angle_threshold_deg) then
                    do
                        ex = current%Xq(2) - current%Xq(1)
                        ey = current%Yq(2) - current%Yq(1)
                        ez = current%Zq(2) - current%Zq(1)
                        if (max(ex, ey, ez) <= cfg%curvature_max_cell_size) exit
                        if (current%level >= MAX_TREE_DEPTH) exit   ! same cap as above
                        call generate_children(current, numquads)
                        ! numpoints, not Max_Points_Per_Octant: movepoints
                        ! walks the list exactly that many times and this leaf
                        ! holds fewer
                        call movepoints(current, points, current%numpoints)
                        call removepoints(current)
                        current => current%child(pos)
                        pos = get_position(current, point)
                        if (current%level > maxlevel) maxlevel = current%level
                    end do
                end if
            end if

            call addpoint(current, ipoint)
        end do

        ! extra root trees on each side of the master, all zero = single tree
        if (min(cfg%trees_xp, cfg%trees_xm, cfg%trees_yp, &
                cfg%trees_ym, cfg%trees_zp, cfg%trees_zm) < 0) then
            call reporterror(MODname//': get_quadtree reports: &
                             &trees_xp/xm/yp/ym/zp/zm must be >= 0.')
        end if
        gridN  = cfg%trees_xm + 1 + cfg%trees_xp
        gridM  = cfg%trees_ym + 1 + cfg%trees_yp
        gridO  = cfg%trees_zm + 1 + cfg%trees_zp
        jstar  = cfg%trees_xm + 1
        istar  = cfg%trees_ym + 1
        elstar = cfg%trees_zm + 1
        if (gridN*gridM*gridO > 1) then
            print '(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a)', &
                '  Forest layout  : master surrounded by (', &
                cfg%trees_xm, ' -x, ', cfg%trees_xp, ' +x, ', &
                cfg%trees_ym, ' -y, ', cfg%trees_yp, ' +y, ', &
                cfg%trees_zm, ' -z, ', cfg%trees_zp, ' +z) trees'
        end if

        allocate(my_forest)
        call get_forest(my_forest, root, gridN, gridM, gridO, &
                        numquads, maxlevel, jstar, istar, elstar)

        ! covers the cells the surface crosses between two sample points
        if (cfg%enable_intersection_refinement .and. &
            cfg%intersection_max_cell_size > 0.0_wp) then
            if (present(elements)) then
                call intersection_refine(my_forest, points, elements, &
                                         cfg%intersection_max_cell_size)
                do itree = 1, my_forest%numberoftrees
                    if (my_forest%tree(itree)%maxlevel > maxlevel) &
                        maxlevel = my_forest%tree(itree)%maxlevel
                end do
            end if
        end if

        ! far-field floor, every tree including the master
        call refine_forest_to_min_level(my_forest, cfg%min_refinement_level)
        do itree = 1, my_forest%numberoftrees
            if (my_forest%tree(itree)%maxlevel > maxlevel) &
                maxlevel = my_forest%tree(itree)%maxlevel
        end do

        call balance_to_fixpoint(my_forest)

        ! every downstream stage loops over these arrays
        call build_leaf_arrays(my_forest)

        ! everything downstream follows the array order, single switch point
        if (morton_ordering) then
            call sort_leaves_morton(my_forest)
            print '(a)', '  Morton (z-curve) leaf ordering: ON'
        end if

        call set_elementID(my_forest)
        call get_faces_connection(my_forest)
        call get_coordID(my_forest)

        if (cfg%save_mesh) then
            print '(a,a)', '  Saving mesh checkpoint: ', trim(cfg%mesh_checkpoint_Filename)
            call save_forest_checkpoint(my_forest, cfg%mesh_checkpoint_Filename)
        end if
    end if

    if (cfg%write_hdf5) call writeforest_HDF5(my_forest, octmeshfilename, cfg%scale)

    if (cfg%write_vtk) call write_vtk(my_forest, cfg%vtk_binary)

    ! Printed whether or not a writer ran, so the numbers are always available.
    print *
    print '(a)',      '  =================================================================================='
    print '(a)',      '   MESH SUMMARY'
    print '(a)',      '  =================================================================================='
    print '(a,i12)',  '    Number of elements          : ', my_forest%Number_Elements
    print '(a,i12)',  '    Number of nodes             : ', my_forest%Number_Nodes
    print '(a,i12)',  '    Number of unique faces      : ', my_forest%Number_Faces
    print '(a,i12)',  '    Number of sides (HDF5)      : ', my_forest%Number_Faces_HDF5
    print '(a,i12)',  '    Number of big master faces  : ', my_forest%Number_MasterFaces
    print '(a,i12)',  '    Number of small slave faces : ', my_forest%Number_SlaveFaces
    print '(a,i12)',  '    Number of trees             : ', my_forest%numberoftrees
    print '(a,i12)',  '    Max refinement level        : ', maxlevel

    call Delete_forest(my_forest)

end subroutine get_quadtree

! ---------------------------------------------------------------------------
! intersection_refine
!
! Splits every cell whose box overlaps an STL triangle down to
! max_cell_size. This is the coverage the point-driven criterion cannot
! give: a cell the surface crosses between two sample points holds no point
! and would stay coarse.
! ---------------------------------------------------------------------------
subroutine intersection_refine(my_forest, points, elements, max_cell_size)
    ! =========================
    ! Arguments
    ! =========================
    type(forest), pointer          :: my_forest
    real(wp), intent(in)           :: points(:,:)
    type(element_type), intent(in) :: elements(:)
    real(wp), intent(in)           :: max_cell_size
    ! =========================
    ! Local variables
    ! =========================
    integer, allocatable :: all_tris(:)
    integer :: ntri, t, i, nkept, nskipped, d, ia, ib, ic
    logical :: on_boundary
    real(wp) :: dom_lo(DIM), dom_hi(DIM)
    type(dynamicquadtreenode), pointer :: root
    ! Domain box = union of the forest root boxes.

    dom_lo =  huge(1.0_wp)
    dom_hi = -huge(1.0_wp)
    do i = 1, my_forest%numberoftrees
        dom_lo(1) = min(dom_lo(1), my_forest%tree(i)%root%Xq(1))
        dom_hi(1) = max(dom_hi(1), my_forest%tree(i)%root%Xq(2))
        dom_lo(2) = min(dom_lo(2), my_forest%tree(i)%root%Yq(1))
        dom_hi(2) = max(dom_hi(2), my_forest%tree(i)%root%Yq(2))
        dom_lo(3) = min(dom_lo(3), my_forest%tree(i)%root%Zq(1))
        dom_hi(3) = max(dom_hi(3), my_forest%tree(i)%root%Zq(2))
    end do

    ! Skip triangles lying in a domain boundary plane: a flat closure cap there
    ! coincides with the domain face, and refining it would only fill the body
    ! cross-section. Exact comparison, a cap only nearly flush is real
    ! geometry.
    ntri = size(elements)
    allocate(all_tris(ntri))
    nkept = 0
    nskipped = 0
    do t = 1, ntri
        ia = elements(t)%vertex(1)
        ib = elements(t)%vertex(2)
        ic = elements(t)%vertex(3)
        on_boundary = .false.
        do d = 1, DIM
            if (points(ia,d) == dom_lo(d) .and. points(ib,d) == dom_lo(d) &
                .and. points(ic,d) == dom_lo(d)) on_boundary = .true.
            if (points(ia,d) == dom_hi(d) .and. points(ib,d) == dom_hi(d) &
                .and. points(ic,d) == dom_hi(d)) on_boundary = .true.
            if (on_boundary) exit
        end do
        if (on_boundary) then
            nskipped = nskipped + 1
        else
            nkept = nkept + 1
            all_tris(nkept) = t
        end if
    end do
    if (nskipped > 0) then
        print '(a,i0,a)', '  Intersection refinement: ', nskipped, &
            ' triangles lying in a domain boundary plane excluded (flush closure caps).'
    end if

!$omp parallel do schedule(static) default(none)                         &
!$omp   shared(my_forest, points, elements, all_tris, nkept, max_cell_size) &
!$omp   private(i, root)
    do i = 1, my_forest%numberoftrees
        root => my_forest%tree(i)%root
        call intersect_descend(root, points, elements, all_tris, nkept, &
                               max_cell_size, my_forest%tree(i)%numberofquads, &
                               my_forest%tree(i)%maxlevel)
    end do
!$omp end parallel do

end subroutine intersection_refine

! ---------------------------------------------------------------------------
! intersect_descend
!
! Descends 'node' with the candidate list cand(1:ncand), keeping only the
! triangles whose box overlap test passes, and splits every leaf still
! overlapping the surface and larger than max_cell_size.
! ---------------------------------------------------------------------------
recursive subroutine intersect_descend(node, points, elements, cand, ncand, &
                                       max_cell_size, numquads, maxlevel_t)
    ! =========================
    ! Arguments
    ! =========================
    type(dynamicquadtreenode), pointer :: node
    real(wp), intent(in)               :: points(:,:)
    type(element_type), intent(in)     :: elements(:)
    integer, intent(in)                :: cand(:)
    integer, intent(in)                :: ncand
    real(wp), intent(in)               :: max_cell_size
    integer, intent(inout)             :: numquads
    integer, intent(inout)             :: maxlevel_t
    ! =========================
    ! Local variables
    ! =========================
    real(wp) :: center(DIM), half(DIM), ex, ey, ez
    integer, allocatable :: mine(:)
    integer :: nmine, k, tri, ia, ib, ic, i
    type(dynamicquadtreenode), pointer :: child

    center(1) = (node%Xq(1) + node%Xq(2)) * 0.5_wp
    center(2) = (node%Yq(1) + node%Yq(2)) * 0.5_wp
    center(3) = (node%Zq(1) + node%Zq(2)) * 0.5_wp
    half(1)   = (node%Xq(2) - node%Xq(1)) * 0.5_wp
    half(2)   = (node%Yq(2) - node%Yq(1)) * 0.5_wp
    half(3)   = (node%Zq(2) - node%Zq(1)) * 0.5_wp

    allocate(mine(ncand))
    nmine = 0
    do k = 1, ncand
        tri = cand(k)
        ia = elements(tri)%vertex(1)
        ib = elements(tri)%vertex(2)
        ic = elements(tri)%vertex(3)
        if (tri_box_overlap(center, half, points(ia,:), points(ib,:), &
                            points(ic,:))) then
            nmine = nmine + 1
            mine(nmine) = tri
        end if
    end do
    if (nmine == 0) return

    if (.not. associated(node%child)) then
        ex = node%Xq(2) - node%Xq(1)
        ey = node%Yq(2) - node%Yq(1)
        ez = node%Zq(2) - node%Zq(1)
        if (max(ex, ey, ez) <= max_cell_size) return
        if (node%level >= MAX_TREE_DEPTH) return   ! same cap as insertion

        call generate_children(node, numquads)
        call movepoints(node, points, node%numpoints)
        call removepoints(node)
        if (node%level + 1 > maxlevel_t) maxlevel_t = node%level + 1
    end if

    do i = 1, Number_Children
        child => node%child(i)
        call intersect_descend(child, points, elements, mine, nmine, &
                               max_cell_size, numquads, maxlevel_t)
    end do

end subroutine intersect_descend

! ---------------------------------------------------------------------------
! refine_forest_to_min_level
!
! Forces a uniform minimum refinement level in every tree, master included.
! Gives a far-field floor to the extension trees, which otherwise stay
! unrefined except where balance reaches them. Plain uniform subdivision, no
! geometric test. min_level <= 0 is a no-op.
! ---------------------------------------------------------------------------
subroutine refine_forest_to_min_level(my_forest, min_level)
    type(forest), pointer :: my_forest
    integer, intent(in)   :: min_level
    integer :: i
    type(dynamicquadtreenode), pointer :: root

    if (min_level <= 0) return

    ! Every tree, master included. Can only add refinement, leaves already at
    ! or above min_level are untouched.
    do i = 1, my_forest%numberoftrees
        root => my_forest%tree(i)%root
        call refine_node_to_min_level(root, min_level, my_forest%tree(i)%numberofquads, &
                                      my_forest%tree(i)%maxlevel)
    end do
    print '(a,i0,a,i0,a)', ' Minimum refinement level ON: whole mesh (all ', &
        my_forest%numberoftrees, ' tree(s), master included) floored to >= level ', &
        min_level

end subroutine refine_forest_to_min_level

! ---------------------------------------------------------------------------
! refine_node_to_min_level
!
! Splits 'node' and its descendants until every leaf below it is at least
! 'level' deep. No geometric test, a plain floor. A node that is already
! refined on entry is left alone and the recursion continues into it.
! ---------------------------------------------------------------------------
recursive subroutine refine_node_to_min_level(node, level, numquads, maxlevel_t)
    ! =========================
    ! Arguments
    ! =========================
    type(dynamicquadtreenode), pointer :: node
    integer, intent(in)                :: level
    integer, intent(inout)             :: numquads
    integer, intent(inout)             :: maxlevel_t
    ! =========================
    ! Local variables
    ! =========================
    type(dynamicquadtreenode), pointer :: child
    integer :: i

    if (.not. associated(node%child)) then
        if (node%level >= level .or. node%level >= MAX_TREE_DEPTH) return
        call generate_children(node, numquads)
        if (node%level + 1 > maxlevel_t) maxlevel_t = node%level + 1
    end if

    do i = 1, Number_Children
        child => node%child(i)
        call refine_node_to_min_level(child, level, numquads, maxlevel_t)
    end do

end subroutine refine_node_to_min_level

! ---------------------------------------------------------------------------
! get_firstquad
!
! Root cell: the bounding box of the point cloud, squared up to a cube.
! ---------------------------------------------------------------------------
subroutine get_firstquad(points, self, numquads)
    ! =========================
    ! Arguments
    ! =========================
    ! subroutine arguments
    real(wp), intent(in)               :: points(:,:)
    type(dynamicquadtreenode), pointer :: self
    integer, intent(out)               :: numquads
    ! =========================
    ! Local variables
    ! =========================
    real(wp) :: dist_x       ! distance between X coordinates
    real(wp) :: dist_y       ! distance between Y coordinates
    real(wp) :: dist_z       ! distance between Z coordinates
    real(wp) :: maxdist      ! longest of the three extents
    real(wp) :: pad        ! padding that squares the box up into a cube
    real(wp) :: epsilon      ! outward margin (see below: zero here)
    real(wp) :: XYZmin(DIM)
    real(wp) :: XYZmax(DIM)

    XYZmin(:) = minval(points, dim=1)
    XYZmax(:) = maxval(points, dim=1)

    dist_x = XYZmax(1) - XYZmin(1)
    dist_y = XYZmax(2) - XYZmin(2)
    dist_z = XYZmax(3) - XYZmin(3)

    maxdist = max(dist_x, dist_y, dist_z)

    ! No padding, unlike preprocess.f90's dedup octree: intersection_refine
    ! needs the root flush with the geometry to spot closure caps lying
    ! exactly in a boundary plane.
    epsilon = 0.0_wp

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

    numquads = 1
    self%level = 1
    self%pos = 0
    self%iquad = numquads
    self%fquad = 0
    self%numpoints = 0

end subroutine get_firstquad

! ---------------------------------------------------------------------------
! get_position
!
! Which of the eight octants the point falls in. Bottom 1=SW 2=SE 3=NE 4=NW,
! top the same at 5..8 (see OcTreeTypes). Ties go to the lower side on every
! axis, so the octants partition the cell.
! ---------------------------------------------------------------------------
function get_position(node, point) result(pos)
    ! =========================
    ! Arguments
    ! =========================
    type(dynamicquadtreenode), pointer :: node
    real(wp), intent(in)               :: point(:)
    integer                            :: pos
    ! =========================
    ! Local variables
    ! =========================
    ! local scalars
    real(wp) :: X_central
    real(wp) :: Y_central
    real(wp) :: Z_central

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
! quadisfull
!
! Equality, not >=: the density floor and depth cap leave leaves holding
! MORE than the maximum, and those must stay "not full" so the split loop
! does not pick them up again.
! ---------------------------------------------------------------------------
function quadisfull(node, Max_Points_Per_Octant)
    type(dynamicquadtreenode), pointer :: node
    integer, intent(in)                :: Max_Points_Per_Octant
    ! Result:
    logical :: quadisfull

    quadisfull = .false.
    if (node%numpoints == Max_Points_Per_Octant) quadisfull = .true.

end function quadisfull

! Prepends a point index to the leaf's list.
subroutine addpoint(node, indexpoint)
    type(dynamicquadtreenode), pointer :: node
    integer, intent(in)                :: indexpoint
    ! Local variables:
    type(innerpoints), pointer :: current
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

! ---------------------------------------------------------------------------
! generate_children
!
! Splits a cell into its eight children, giving each its geometry, its quad
! index, and its exact integer Morton anchor.
! ---------------------------------------------------------------------------
subroutine generate_children(node, numquads)
    type(dynamicquadtreenode), pointer :: node
    integer, intent(inout)             :: numquads

    type(dynamicquadtreenode), pointer :: childnode
    integer     :: ichild
    integer(i8) :: step

    if (node%level >= MAX_TREE_DEPTH) then
        call reporterror(MODname//': generate_children reports: &
                        &refinement level exceeds MAX_TREE_DEPTH; Morton &
                        &anchors would overflow.')
    end if

    ! child side length in anchor-grid units (see MortonModule)
    step = ishft(1_i8, MAX_TREE_DEPTH - node%level)

    allocate(node%child(Number_Children))

    do ichild=1,Number_Children

        numquads = numquads + 1

        childnode => node%child(ichild)
        call get_quadgeometry(node, childnode, ichild)
        childnode%father => node
        childnode%iquad = numquads
        childnode%fquad = node%iquad
        childnode%level = node%level + 1
        childnode%pos = ichild
        childnode%numpoints = 0

        ! exact integer anchor: parent anchor plus 0/1 child side per axis
        childnode%ix = node%ix + step*child_offset_x(ichild)
        childnode%iy = node%iy + step*child_offset_y(ichild)
        childnode%iz = node%iz + step*child_offset_z(ichild)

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
    type(dynamicquadtreenode), pointer :: node
    type(dynamicquadtreenode), pointer :: childnode
    integer, intent(in)                :: ichild
    ! =========================
    ! Local variables
    ! =========================
    real(wp) :: delta
    integer  :: i

    delta = (node%Xq(2)-node%Xq(1))*0.5_wp

    ! the top four children share the x/y footprint of the bottom four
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

! ---------------------------------------------------------------------------
! movepoints
!
! Redistributes a cell's points among its children. Max_Points_Per_Octant is
! a COUNT, not a capacity: the list is walked exactly that many times, so it
! must equal the cell's numpoints or this runs off the end.
! ---------------------------------------------------------------------------
subroutine movepoints(node, points, Max_Points_Per_Octant)
    ! =========================
    ! Arguments
    ! =========================
    type(dynamicquadtreenode), pointer :: node
    real(wp), intent(in), target       :: points(:,:)
    integer, intent(in)                :: Max_Points_Per_Octant
    ! =========================
    ! Local variables
    ! =========================
    ! Local pointers:
    type(innerpoints), pointer         :: currentpoint => null()
    type(dynamicquadtreenode), pointer :: childnode
    real(wp), pointer                  :: point(:) => null()
    integer :: i
    integer :: ipoint
    integer :: pos

    currentpoint => node%points
    do i=1,Max_Points_Per_Octant
        ipoint = currentpoint%indexpoint

        point => points(ipoint,:)

        pos = get_position(node, point)
        childnode => node%child(pos)
        call addpoint(childnode, ipoint)
        currentpoint => currentpoint%next
    end do
    node%numpoints = 0

end subroutine movepoints

! Frees the leaf's point list.
subroutine removepoints(node)
    type(dynamicquadtreenode), pointer :: node

    type(innerpoints), pointer :: current => null()

    do while (associated(node%points))
        current => node%points
        node%points => current%next
        deallocate(current)
    end do
    node%numpoints = 0

end subroutine removepoints


! ---------------------------------------------------------------------------
! neighbour_greater_or_equals
!
! Face neighbour of 'self' in the given direction, at the same level or
! coarser, or null when the face lies on the tree boundary.
!
! Crossing the face of a sibling stays inside the parent, so that case is a
! single hop through a table of paired child positions. Otherwise the search
! recurses on the father and comes back down into the mirrored child, if that
! neighbour has children at all. It never descends past the neighbour's own
! level, which is what 'greater or equal' means. Direction codes in
! OcTreeTypes.
! ---------------------------------------------------------------------------
recursive subroutine neighbour_greater_or_equals(direction, self, node)
    ! =========================
    ! Arguments
    ! =========================
    integer, intent(in) :: direction
    type(dynamicquadtreenode), pointer :: self
    type(dynamicquadtreenode), pointer :: node
    ! =========================
    ! Local variables
    ! =========================
    integer, parameter :: N=1, S=2, E=3, W=4, Y=5, Z=6
    integer, parameter :: SW=5, SE=6, NE=7, NW=8
    integer, parameter :: ZSW=1, ZSE=2, ZNE=3, ZNW=4

    nullify(node)
    if (direction==N) then
        if (.not.associated(self%father)) then
            node=>null();
            return
        end if
        if (self%pos==SW) then
            node=>self%father%child(NW)
            return
        end if
        if (self%pos==SE) then
            node=>self%father%child(NE)
            return
        end if
        if (self%pos==ZSW) then
            node=>self%father%child(ZNW)
            return
        end if
        if (self%pos==ZSE) then
            node=>self%father%child(ZNE)
            return
        end if

        call neighbour_greater_or_equals(direction, self%father, node)

        if (.not.associated(node)) return
        if (.not.associated(node%child)) return
        if (self%pos==NW)  then
            node=>node%child(SW)
            return
        end if
        if (self%pos==NE) then
            node=>node%child(SE)
            return
        end if
        if (self%pos==ZNW)  then
            node=>node%child(ZSW)
            return
        end if
        if (self%pos==ZNE) then
            node=>node%child(ZSE)
            return
        end if
    end if

    if (direction==S) then
        if (.not.associated(self%father)) then
            node=>null();
            return
        end if
        if (self%pos==NW) then
            node=>self%father%child(SW)
            return
        end if
        if (self%pos==NE) then
            node=>self%father%child(SE)
            return
        end if
        if (self%pos==ZNW) then
            node=>self%father%child(ZSW)
            return
        end if
        if (self%pos==ZNE) then
            node=>self%father%child(ZSE)
            return
        end if

        call neighbour_greater_or_equals(direction, self%father, node)

        if (.not.associated(node)) return
        if (.not.associated(node%child)) return
        if (self%pos==SW)  then
            node=>node%child(NW)
            return
        end if
        if (self%pos==SE) then
            node=>node%child(NE)
            return
        end if
        if (self%pos==ZSW)  then
            node=>node%child(ZNW)
            return
        end if
        if (self%pos==ZSE) then
            node=>node%child(ZNE)
            return
        end if
    end if

    if (direction==E) then
        if (.not.associated(self%father)) then
            node=>null();
            return
        end if
        if (self%pos==SW) then
            node=>self%father%child(SE)
            return
        end if
        if (self%pos==NW) then
            node=>self%father%child(NE)
            return
        end if
        if (self%pos==ZSW) then
            node=>self%father%child(ZSE)
            return
        end if
        if (self%pos==ZNW) then
            node=>self%father%child(ZNE)
            return
        end if

        call neighbour_greater_or_equals(direction, self%father, node)

        if (.not.associated(node)) return
        if (.not.associated(node%child)) return
        if (self%pos==NE)  then
            node=>node%child(NW)
            return
        end if
        if (self%pos==SE) then
            node=>node%child(SW)
            return
        end if
        if (self%pos==ZNE)  then
            node=>node%child(ZNW)
            return
        end if
        if (self%pos==ZSE) then
            node=>node%child(ZSW)
            return
        end if

    end if
    if (direction==W) then
        if (.not.associated(self%father)) then
            node=>null();
            return
        end if
        if (self%pos==SE) then
            node=>self%father%child(SW)
            return
        end if
        if (self%pos==NE) then
            node=>self%father%child(NW)
            return
        end if
        if (self%pos==ZSE) then
            node=>self%father%child(ZSW)
            return
        end if
        if (self%pos==ZNE) then
            node=>self%father%child(ZNW)
            return
        end if

        call neighbour_greater_or_equals(direction, self%father, node)

        if (.not.associated(node)) return
        if (.not.associated(node%child)) return
        if (self%pos==NW)  then
            node=>node%child(NE)
            return
        end if
        if (self%pos==SW) then
            node=>node%child(SE)
            return
        end if
        if (self%pos==ZNW)  then
            node=>node%child(ZNE)
            return
        end if
        if (self%pos==ZSW) then
            node=>node%child(ZSE)
            return
        end if
    end if
    if (direction==Y) then
        if (.not.associated(self%father)) then
            node=>null();
            return
        end if
        if (self%pos==ZSW) then
            node=>self%father%child(SW)
            return
        end if
        if (self%pos==ZSE) then
            node=>self%father%child(SE)
            return
        end if
        if (self%pos==ZNW) then
            node=>self%father%child(NW)
            return
        end if
        if (self%pos==ZNE) then
            node=>self%father%child(NE)
            return
        end if

        call neighbour_greater_or_equals(direction, self%father, node)

        if (.not.associated(node)) return
        if (.not.associated(node%child)) return
        if (self%pos==NW)  then
            node=>node%child(ZNW)
            return
        end if
        if (self%pos==NE) then
            node=>node%child(ZNE)
            return
        end if
        if (self%pos==SW)  then
            node=>node%child(ZSW)
            return
        end if
        if (self%pos==SE) then
            node=>node%child(ZSE)
            return
        end if
    end if

    if (direction==Z) then
        if (.not.associated(self%father)) then
            node=>null();
            return
        end if
        if (self%pos==SW) then
            node=>self%father%child(ZSW)
            return
        end if
        if (self%pos==SE) then
            node=>self%father%child(ZSE)
            return
        end if
        if (self%pos==NW) then
            node=>self%father%child(ZNW)
            return
        end if
        if (self%pos==NE) then
            node=>self%father%child(ZNE)
            return
        end if

        call neighbour_greater_or_equals(direction, self%father, node)

        if (.not.associated(node)) return
        if (.not.associated(node%child)) return
        if (self%pos==ZSW)  then
            node=>node%child(SW)
            return
        end if
        if (self%pos==ZSE) then
            node=>node%child(SE)
            return
        end if
        if (self%pos==ZNW)  then
            node=>node%child(NW)
            return
        end if
        if (self%pos==ZNE) then
            node=>node%child(NE)
            return
        end if
    end if

end subroutine neighbour_greater_or_equals

! ---------------------------------------------------------------------------
! neighbours_smaller_size
!
! Collects the leaves below 'neighbour' that touch the face shared with
! 'self'. Breadth-first descent restricted to the four face-adjacent
! children per level, so the output follows the FIFO order. Under 2:1
! balance that gives at most 4 leaves, but the queue handles any depth.
! ---------------------------------------------------------------------------
subroutine neighbours_smaller_size(direction, self, neighbour, neigh, nn)
    ! =========================
    ! Arguments
    ! =========================
    integer :: direction
    type(dynamicquadtreenode), pointer :: self
    type(dynamicquadtreenode), pointer :: neighbour
    type(leaf_ref), allocatable, intent(out) :: neigh(:)
    integer, intent(out) :: nn
    ! =========================
    ! Local variables
    ! =========================
    type(leaf_ref), allocatable :: queue(:), found(:), tmp(:)
    type(dynamicquadtreenode), pointer :: current
    integer :: qhead, qtail, k

    nn = 0
    if (.not.associated(neighbour)) return

    allocate(queue(8), found(8))
    qhead = 1
    qtail = 1
    queue(1)%p => neighbour

    do while (qhead <= qtail)
        current => queue(qhead)%p
        qhead = qhead + 1
        if (.not.associated(current%child)) then
            if (nn == size(found)) then
                allocate(tmp(2*size(found)))
                tmp(1:nn) = found(1:nn)
                call move_alloc(tmp, found)
            end if
            nn = nn + 1
            found(nn)%p => current
        else
            if (qtail+4 > size(queue)) then
                allocate(tmp(2*size(queue)))
                tmp(1:qtail) = queue(1:qtail)
                call move_alloc(tmp, queue)
            end if
            do k = 1, 4
                qtail = qtail + 1
                queue(qtail)%p => current%child(face_children(k, direction))
            end do
        end if
    end do

    if (nn > 0) then
        allocate(neigh(nn))
        neigh(1:nn) = found(1:nn)
    end if

end subroutine neighbours_smaller_size


! ---------------------------------------------------------------------------
! balance_face
!
! Enforces the 2:1 constraint between leaf 'self' and its face neighbour in
! direction dir: any neighbour coarser by more than one level is refined
! until it holds. The search runs inside self's own tree first, then
! continues from the adjacent tree's root when self sits on a seam.
! ---------------------------------------------------------------------------
subroutine balance_face(dir, self, numquads, root_nb, numquads_nb, cross_tree, maxlevel_nb)
    ! =========================
    ! Arguments
    ! =========================
    integer, intent(in)                :: dir
    type(dynamicquadtreenode), pointer :: self
    integer, intent(inout)             :: numquads      ! quad count, self's tree
    type(dynamicquadtreenode), pointer :: root_nb       ! may be disassociated
    integer, intent(inout)             :: numquads_nb   ! quad count, adjacent tree
    logical, intent(in)                :: cross_tree    ! an adjacent tree exists
    integer, intent(inout)             :: maxlevel_nb   ! max level, adjacent tree
    ! =========================
    ! Local variables
    ! =========================
    type(dynamicquadtreenode), pointer :: node
    integer :: d
    ! intra-tree pass: refine the same-tree neighbour until it is at
    ! most one level coarser than self

    call neighbour_greater_or_equals(dir, self, node)
    if (associated(node)) then
        d = self%level - node%level
        if (d <= 1) return
        do while (d > 1)
            call generate_children(node, numquads)
            call neighbour_greater_or_equals(dir, self, node)
            if (.not. associated(node)) exit
            d = self%level - node%level
        end do
    end if

    ! cross-tree pass: self sits on the tree boundary; continue in the
    ! face-adjacent tree of the forest
    if (.not. associated(node) .and. cross_tree) then
        call get_tree_face_neighbour(dir, self, root_nb, node)
        d = self%level - node%level
        if (d <= 1) return
        do while (d > 1)
            call generate_children(node, numquads_nb)
            ! +1: the children sit one level below the node just split.
            ! Under-recording caps the neighbour tree's maxlevel and breaks 2:1
            ! across trees.
            if (node%level + 1 > maxlevel_nb) maxlevel_nb = node%level + 1
            call get_tree_face_neighbour(dir, self, root_nb, node)
            d = self%level - node%level
        end do
    end if
end subroutine balance_face


! Walks 'level' steps up from 'quad'. Caller must keep level <=
! quad%level - 1, or this runs off the root's null father.
subroutine ancestor(quad, anc, level)

    type(dynamicquadtreenode), pointer :: quad
    type(dynamicquadtreenode), pointer :: anc
    integer :: level

    integer :: i

    anc=>quad
    do i=1,level
        anc=>anc%father
    end do

end subroutine ancestor

! ---------------------------------------------------------------------------
! get_tree_face_neighbour
!
! Locate, inside the face-adjacent tree rooted at 'root', the quad facing
! 'self' across the shared tree face. The path of 'self' from its own root
! is replayed top-down, reflecting each corner position across the shared
! face; ancestors not lying on that face leave the cursor unchanged. Descent
! stops at a leaf or at self's level.
! ---------------------------------------------------------------------------
subroutine get_tree_face_neighbour(dir, self, root, neighbour)
    ! =========================
    ! Arguments
    ! =========================
    integer, intent(in)                :: dir
    type(dynamicquadtreenode), pointer :: self
    type(dynamicquadtreenode), pointer :: root
    type(dynamicquadtreenode), pointer :: neighbour
    ! =========================
    ! Local variables
    ! =========================
    ! face_mirror(p,dir): corner p reflected across tree face dir, 0 when p
    ! does not touch it. Corners: bottom 1=SW 2=SE 3=NE 4=NW, top 5 to 8 alike.
    integer, parameter :: face_mirror(8,6) = reshape( [ &
        0, 0, 2, 1, 0, 0, 6, 5,   & ! N
        4, 3, 0, 0, 8, 7, 0, 0,   & ! S
        0, 1, 4, 0, 0, 5, 8, 0,   & ! E
        2, 0, 0, 3, 6, 0, 0, 7,   & ! W
        0, 0, 0, 0, 1, 2, 3, 4,   & ! up   (+z): top corners -> bottom
        5, 6, 7, 8, 0, 0, 0, 0 ], & ! down (-z): bottom corners -> top
        [8,6] )
    type(dynamicquadtreenode), pointer :: anc
    integer :: i, c
    ! i replays the ancestor levels. It starts at 2 because level 1 is the tree
    ! root, whose pos is 0 and out of bounds for face_mirror.

    neighbour => root
    i = 2
    do while (associated(neighbour%child) .and. neighbour%level < self%level)
        ! Every ancestor of a cell touching the tree face must touch it too, so
        ! c == 0 past self's level means the replay cannot progress. Fail
        ! loudly.
        if (i > self%level) then
            call reporterror(MODname//': get_tree_face_neighbour reports: &
                                &cross-tree face replay failed to descend.')
        end if
        call ancestor(self, anc, self%level - i)
        c = face_mirror(anc%pos, dir)
        if (c /= 0) neighbour => neighbour%child(c)
        i = i + 1
    end do
end subroutine get_tree_face_neighbour

! ---------------------------------------------------------------------------
! get_forest
!
! Builds the n by m by o forest around the caller-built root. Every tree is a
! cube of the same size. The master tree, at grid position (jstar, istar,
! elstar), adopts the root it is given; the others get a fresh one placed by
! get_firstquad_ext. Also fills the connectivity table mapping a grid
! position to a tree index, which the neighbour search uses to cross a seam.
! ---------------------------------------------------------------------------
subroutine get_forest(my_forest, quadtree, n, m, o, numquads, maxlevel, &
                        jstar, istar, elstar)
    ! =========================
    ! Arguments
    ! =========================
    type(forest), pointer :: my_forest
    type (dynamicquadtreenode), pointer :: quadtree
    integer, intent(in) :: numquads
    integer, intent(in) :: maxlevel
    integer :: n
    integer :: m,o
    ! Grid indices of the MASTER tree (the one adopting the
    ! caller-built root), see the forest type in OcTreeTypes.
    integer, intent(in) :: jstar, istar, elstar
    ! =========================
    ! Local variables
    ! =========================
    type (dynamicquadtreenode), pointer :: current
    type (dynamicquadtreenode), pointer :: current2
    integer :: ierr
    integer :: i, j, l, x, y, z, el, master

    master = (elstar-1)*m*n + (istar-1)*n + jstar

    allocate (my_forest%tree(n*m*o),stat=ierr)
    if (ierr /= 0) then
        call reporterror(MODname//': get_forest reports: &
                        &Unsuccessful allocation of the tree array.')
    end if
    my_forest%numberoftrees=n*m*o
    do i=1, n*m*o
        my_forest%tree(i)%index_tree=i
        my_forest%tree(i)%numberofquads=1
        my_forest%tree(i)%numberofleaves=0
        my_forest%tree(i)%maxlevel=1
        my_forest%tree(i)%root=>null()
    end do
    ! the master tree adopts the caller-built root below; allocating
    ! it here would leak that node when the pointer is reassigned
    do i=1,n*m*o
        if (i /= master) allocate(my_forest%tree(i)%root)
    end do
    allocate(my_forest%connectivity(o,m,n))
    my_forest%Grid_M=m
    my_forest%Grid_N=n
    my_forest%Grid_O=o
    my_forest%jstar  = jstar
    my_forest%istar  = istar
    my_forest%elstar = elstar
    my_forest%master_tree = master
    l=1
    do el=1, o
        do i=1,m
            do j=1,n
                my_forest%connectivity(el,i,j)=l
                l=l+1
            end do
        end do
    end do

    my_forest%tree(master)%root=>quadtree
    my_forest%tree(master)%numberofquads=numquads
    my_forest%tree(master)%maxlevel=maxlevel
    l=0

    ! Skip on the master's linear index, not on (i==1 .and. j==1): the latter
    ! would also match position (1,1) of every upper z layer and leave those
    ! roots uninitialized.
    do el=1,o
        do i=1,m
            do j=1,n
            l=l+1
            if (l == master) cycle
                x = j - jstar
                y = i - istar
                z = el - elstar

                current=>my_forest%tree(master)%root
                current2=>my_forest%tree(l)%root
                call get_firstquad_ext(current, current2, my_forest%tree(l)%numberofquads, x, y, z)
            end do
        end do
    end do


end subroutine get_forest

! ---------------------------------------------------------------------------
! get_firstquad_ext
!
! Places the root of an extension tree by offsetting the master root by
! (k,l,m) whole root sides. All trees are cubes of the same size, so the
! offset is exact and the seams line up.
! ---------------------------------------------------------------------------
subroutine get_firstquad_ext(current, current2, numquads, k, l, m)
    type(dynamicquadtreenode), pointer :: current
    type(dynamicquadtreenode), pointer :: current2
    integer, intent (inout) :: numquads
    integer, intent(in) :: k,l, m

    current2%Xq(1)=current%Xq(1) + k*(current%Xq(2)-current%Xq(1))
    current2%Xq(2)=current%Xq(2) + k*(current%Xq(2)-current%Xq(1))

    current2%Yq(1)=current%Yq(1) + l*(current%Yq(2)-current%Yq(1))
    current2%Yq(2)=current%Yq(2) + l*(current%Yq(2)-current%Yq(1))

    current2%Zq(1)=current%Zq(1) + m*(current%Zq(2)-current%Zq(1))
    current2%Zq(2)=current%Zq(2) + m*(current%Zq(2)-current%Zq(1))

    numquads=1
    current2%level = 1
    current2%pos = 0
    current2%iquad = numquads
    current2%fquad = 0
    current2%numpoints = 0

end subroutine get_firstquad_ext

! ---------------------------------------------------------------------------
! grid_position_of
!
! Grid position (el, i, j) of tree 'index', the inverse of the
! row-major numbering l = (el-1)*m*n + (i-1)*n + j, in O(1). Runs on
! every boundary-face neighbour query, so it avoids scanning the
! connectivity array.
! ---------------------------------------------------------------------------
subroutine grid_position_of(my_forest, index, el, i, j)
    type(forest), pointer :: my_forest
    integer, intent(in)  :: index
    integer, intent(out) :: el, i, j
    integer :: rem

    el  = (index - 1) / (my_forest%Grid_M * my_forest%Grid_N) + 1
    rem = mod(index - 1, my_forest%Grid_M * my_forest%Grid_N)
    i   = rem / my_forest%Grid_N + 1
    j   = mod(rem, my_forest%Grid_N) + 1
end subroutine grid_position_of

! ---------------------------------------------------------------------------
! get_tree_neighbour
!
! Index of the tree adjacent to tree 'ind' in the given geometric
! direction (0 = domain boundary, no such tree). Physical directions
! (N=+y, S=-y, E=+x, W=-x, 5=+z, 6=-z) map onto grid steps through the
! forest frame: columns j always grow +x, layers el always grow +z,
! and rows i always grow +y.
! ---------------------------------------------------------------------------
subroutine get_tree_neighbour(my_forest, direction, ind, ind_n)
    ! =========================
    ! Arguments
    ! =========================
    type(forest), pointer :: my_forest
    integer, intent(in) :: direction
    integer, intent(in) :: ind
    integer, intent(inout) :: ind_n
    ! =========================
    ! Local variables
    ! =========================
    integer :: el, i, j

    call grid_position_of(my_forest, ind, el, i, j)

    select case (direction)
    case (1)                        ! N, +y
        i = i + 1
    case (2)                        ! S, -y
        i = i - 1
    case (3)                        ! E, +x
        j = j + 1
    case (4)                        ! W, -x
        j = j - 1
    case (5)                        ! up, +z
        el = el + 1
    case (6)                        ! down, -z
        el = el - 1
    end select

    if (i < 1 .or. i > my_forest%Grid_M .or. j < 1 .or. j > my_forest%Grid_N .or. &
        el < 1 .or. el > my_forest%Grid_O) then
        ind_n = 0
    else
        ind_n = my_forest%connectivity(el, i, j)
    end if

end subroutine get_tree_neighbour



! Deepest refinement level over all trees of the forest.
function get_max_level(my_forest) result(ind)
    type(forest), pointer :: my_forest
    integer :: ind

    integer i,m

    ind=1
    do i=1, my_forest%numberoftrees
        if (my_forest%tree(i)%maxlevel>ind) then
            ind=my_forest%tree(i)%maxlevel
        end if
    end do
end function get_max_level

! ---------------------------------------------------------------------------
! balance
!
! Cross-tree 2:1 enforcement, finest level first. One pass is not enough:
! refining a neighbour opens new level gaps, hence balance_to_fixpoint.
! ---------------------------------------------------------------------------
subroutine balance(my_forest)
    ! =========================
    ! Arguments
    ! =========================
    type(forest), pointer :: my_forest
    ! =========================
    ! Local variables
    ! =========================
    type(forest), pointer :: current_forest
    type(dynamicquadtreenode), pointer :: self
    integer :: max, i, j, l, dir
    integer :: n_dir(6)

    max=get_max_level(my_forest)

    do while (max>1)
        do j=1, my_forest%numberoftrees
            if (my_forest%tree(j)%maxlevel==max) then
                current_forest=>my_forest
                do dir = 1, 6
                    call get_tree_neighbour(current_forest, dir, j, n_dir(dir))
                end do

                l=max
                do while (l>1)
                    current_forest=>my_forest
                    self=>my_forest%tree(j)%root
                    call iterate_balance_tree(current_forest, self, j, l, n_dir)
                    l=l-1
                end do
            end if
        end do
        max=max-1
    end do
end subroutine balance

! ---------------------------------------------------------------------------
! balance_to_fixpoint
!
! Balance propagates 2:1 across trees, balance_check enforces it within
! each, and the second can create fine leaves on a seam that break the
! first again. Iterating the pair settles it: refinement only adds cells, so
! a stationary quad count means both passes are no-ops.
! ---------------------------------------------------------------------------
subroutine balance_to_fixpoint(my_forest)
    ! =========================
    ! Arguments
    ! =========================
    type(forest), pointer :: my_forest
    ! =========================
    ! Local variables
    ! =========================
    integer :: j, quads_before, quads_after, spin
    logical :: tty
    character(len=4), parameter :: wheel = '|/-\'
    ! Spinner only on a terminal: in a redirected log a carriage return
    ! does not clear the line.

    tty = isatty(6)
    spin = 0
    write(*,'(a)', advance='no') '  Balancing in progress...'
    flush(6)
    do
        quads_before = 0
        do j = 1, my_forest%numberoftrees
            quads_before = quads_before + my_forest%tree(j)%numberofquads
        end do

        call balance(my_forest)
        call balance_check(my_forest)

        if (tty) then
            ! Overwrite the same line each sweep (carriage return, no
            ! newline) so the cursor "turns" while balancing runs.
            spin = mod(spin, 4) + 1
            write(*,'(a,a1)', advance='no') &
                achar(13)//'  Balancing in progress...  ', wheel(spin:spin)
            flush(6)
        end if

        quads_after = 0
        do j = 1, my_forest%numberoftrees
            quads_after = quads_after + my_forest%tree(j)%numberofquads
        end do
        if (quads_after == quads_before) exit
    end do
    if (tty) then
        write(*,'(a)') achar(13)//'  Balancing in progress...  done  '
    else
        write(*,'(a)') '  done'
    end if
end subroutine balance_to_fixpoint

! ---------------------------------------------------------------------------
! build_leaf_arrays
!
! Linearizes the forest: gathers each tree's leaf cells into the contiguous
! array tree%leaves(1:numberofleaves), in depth-first order (children 1..8).
! Called once, after the tree structure is final (post balance_check). Every
! stage downstream indexes these arrays instead of chasing pointers.
! ---------------------------------------------------------------------------
subroutine build_leaf_arrays(my_forest)
    type(forest), pointer :: my_forest
    type(dynamicquadtreenode), pointer :: root
    integer :: i, n

    do i = 1, my_forest%numberoftrees
        root => my_forest%tree(i)%root
        n = 0
        call count_leaves(root, n)
        if (allocated(my_forest%tree(i)%leaves)) deallocate(my_forest%tree(i)%leaves)
        allocate(my_forest%tree(i)%leaves(n))
        my_forest%tree(i)%numberofleaves = n
        n = 0
        call fill_leaves(root, my_forest%tree(i)%leaves, n)
    end do
end subroutine build_leaf_arrays

! Adds the number of leaves below 'self' to n, by descent.
recursive subroutine count_leaves(self, n)
    type(dynamicquadtreenode), pointer :: self
    integer, intent(inout) :: n
    type(dynamicquadtreenode), pointer :: current
    integer :: i

    if (.not.associated(self%child)) then
        n = n + 1
    else
        do i = 1, Number_Children
            current => self%child(i)
            call count_leaves(current, n)
        end do
    end if
end subroutine count_leaves

! ---------------------------------------------------------------------------
! fill_leaves
!
! Writes a pointer to every leaf below 'self' into leaves(:), in descent
! order. Call count_leaves first to size the array.
! ---------------------------------------------------------------------------
recursive subroutine fill_leaves(self, leaves, n)
    type(dynamicquadtreenode), pointer :: self
    type(leaf_ref), intent(inout) :: leaves(:)
    integer, intent(inout) :: n

    type(dynamicquadtreenode), pointer :: current
    integer :: i

    if (.not.associated(self%child)) then
        n = n + 1
        leaves(n)%p => self
    else
        do i = 1, Number_Children
            current => self%child(i)
            call fill_leaves(current, leaves, n)
        end do
    end if
end subroutine fill_leaves


! ---------------------------------------------------------------------------
! Delete_forest
!
! Frees every tree of the forest, its leaf array and its connectivity
! table.
! ---------------------------------------------------------------------------
subroutine Delete_forest(my_forest)
    type(forest), pointer :: my_forest

    type(dynamicquadtreenode), pointer :: root
    integer :: i, k

    do i = 1, my_forest%numberoftrees
        if (allocated(my_forest%tree(i)%leaves)) then
            ! Checkpoint leaves are standalone allocations, outside the
            ! child hierarchy, so Delete_quadtree cannot reach them.
            if (my_forest%from_checkpoint) then
                do k = 1, my_forest%tree(i)%numberofleaves
                    if (associated(my_forest%tree(i)%leaves(k)%p)) &
                        deallocate(my_forest%tree(i)%leaves(k)%p)
                end do
            end if
            deallocate(my_forest%tree(i)%leaves)
        end if
        root => my_forest%tree(i)%root
        call Delete_quadtree(root)
        deallocate(my_forest%tree(i)%root)
        nullify(my_forest%tree(i)%root)
    end do
    deallocate(my_forest%tree)
    if (associated(my_forest%connectivity)) deallocate(my_forest%connectivity)
    deallocate(my_forest)
end subroutine

! ---------------------------------------------------------------------------
! Delete_quadtree
!
! Frees a node and everything below it, children first, then its own
! point list.
! ---------------------------------------------------------------------------
recursive subroutine Delete_quadtree(self)
    type(dynamicquadtreenode), pointer :: self
    type(dynamicquadtreenode), pointer :: child_ptr
    integer :: i

    if (associated(self%child)) then
        do i = 1, Number_Children
            child_ptr => self%child(i)
            call Delete_quadtree(child_ptr)
        end do
        deallocate(self%child)
        nullify(self%child)
    end if

    ! internal nodes normally hold no points, but free them regardless
    ! so a broken invariant upstream cannot leak
    if (associated(self%points)) call removepoints(self)

end subroutine Delete_quadtree

! ---------------------------------------------------------------------------
! get_faces_connection
!
! Numbers every face of the forest and classifies it, which is what the HDF5
! writer later turns into SideInfo.
!
! Each leaf is visited once and each of its six faces takes a global number
! the first time it is seen. A face with no neighbour is a domain boundary,
! two leaves of the same level share a conforming face, and a level
! difference gives a mortar: one big master face against four small slaves.
! ---------------------------------------------------------------------------
subroutine get_faces_connection(my_forest)
    ! =========================
    ! Arguments
    ! =========================
    type(forest), pointer :: my_forest
    ! =========================
    ! Local variables
    ! =========================
    integer :: n, i, j, n_hdf5, ii
    integer :: n_boundary, n_interior, Number_MasterFaces, Number_SlaveFaces
    type(dynamicquadtreenode), pointer :: node, elem
    type(leaf_ref), allocatable :: neigh(:)
    integer :: nn, idx
    ! CGNS mortar child reordering
    integer :: buf_eID(4)     ! Element_ID of the 4 slave children
    integer :: buf_fnum(4)    ! opposite face number, same for all 4 children
    integer :: cgns_order(4)  ! permutation matching the CGNS Mortarpos order
    integer :: opp_fnum       ! opposite face number of the current face i
    integer :: ll             ! loop index over the 4 children

    n          = 0
    n_hdf5     = 0
    n_boundary = 0
    n_interior = 0
    Number_MasterFaces   = 0
    Number_SlaveFaces    = 0

    do j = 1, my_forest%numberoftrees
        do idx = 1, my_forest%tree(j)%numberofleaves
            elem => my_forest%tree(j)%leaves(idx)%p
            do i = 1, 6
                if (elem%face(i,1,1) == 0) then
                    n = n + 1
                    elem%face(i,1,1) = n

                    ! mapping: CGNS face index (i) -> geometric direction (ii)
                    if (i==1) ii=6
                    if (i==2) ii=2
                    if (i==3) ii=3
                    if (i==4) ii=1
                    if (i==5) ii=4
                    if (i==6) ii=5

                    nullify(node)
                    call get_neighbors(my_forest, ii, elem, node, neigh, nn, j)

                    if (nn == 0) then              !--- domain boundary face ---

                        select case (ii)
                        case (1); elem%face(i,2,1) = 4
                        case (2); elem%face(i,2,1) = 3
                        case (3); elem%face(i,2,1) = 2
                        case (4); elem%face(i,2,1) = 1
                        case (5); elem%face(i,2,1) = 6
                        case (6); elem%face(i,2,1) = 5
                        end select
                        n_boundary = n_boundary + 1

                    else                           !--- interior face ---

                        if (nn == 1) then

                            if (elem%level == neigh(1)%p%level) then   !--- conforming interior face ---

                                ! not a leaf => leaf arrays are stale, pairing
                                ! below is junk
                                if (associated(neigh(1)%p%child)) &
                                    write(*,*) 'WARNING: conforming neighbour is not a leaf, Element_ID=', neigh(1)%p%Element_ID
                                elem%face(i,2,1) = -2
                                elem%face(i,3,1) = neigh(1)%p%Element_ID
                                select case (i)
                                    case(1)
                                        neigh(1)%p%face(6,1,1) = -n
                                        neigh(1)%p%face(6,2,1) = -2
                                        neigh(1)%p%face(6,3,1) = elem%Element_ID
                                        neigh(1)%p%face(6,3,2) = 1
                                        elem%face(i,3,2) = 6
                                    case(2)
                                        neigh(1)%p%face(4,1,1) = -n
                                        neigh(1)%p%face(4,2,1) = -2
                                        neigh(1)%p%face(4,3,1) = elem%Element_ID
                                        neigh(1)%p%face(4,3,2) = 2
                                        elem%face(i,3,2) = 4
                                    case(3)
                                        neigh(1)%p%face(5,1,1) = -n
                                        neigh(1)%p%face(5,2,1) = -2
                                        neigh(1)%p%face(5,3,1) = elem%Element_ID
                                        neigh(1)%p%face(5,3,2) = 3
                                        elem%face(i,3,2) = 5
                                    case(4)
                                        neigh(1)%p%face(2,1,1) = -n
                                        neigh(1)%p%face(2,2,1) = -2
                                        neigh(1)%p%face(2,3,1) = elem%Element_ID
                                        neigh(1)%p%face(2,3,2) = 4
                                        elem%face(i,3,2) = 2
                                    case(5)
                                        neigh(1)%p%face(3,1,1) = -n
                                        neigh(1)%p%face(3,2,1) = -2
                                        neigh(1)%p%face(3,3,1) = elem%Element_ID
                                        neigh(1)%p%face(3,3,2) = 5
                                        elem%face(i,3,2) = 3
                                    case(6)
                                        neigh(1)%p%face(1,1,1) = -n
                                        neigh(1)%p%face(1,2,1) = -2
                                        neigh(1)%p%face(1,3,1) = elem%Element_ID
                                        neigh(1)%p%face(1,3,2) = 6
                                        elem%face(i,3,2) = 1
                                end select
                                n_interior = n_interior + 1

                            end if

                            if (elem%level .GT. neigh(1)%p%level) then   !--- slave mortar ---

                                ! Fatal, not a warning: the mortar encoding
                                ! below assumes exactly one level of
                                ! difference. Writing the mesh anyway produces
                                ! connectivity the solver cannot interpret.
                                if (elem%level - neigh(1)%p%level >= 2) then
                                    write(*,*) 'Element_ID=', elem%Element_ID, '(level=', elem%level, &
                                        ') vs Element_ID=', neigh(1)%p%Element_ID, &
                                        '(level=', neigh(1)%p%level, ') on face', i
                                    call reporterror(MODname//': get_faces_connection reports: &
                                                        &2:1 balance violation between neighbouring &
                                                        &elements.')
                                end if

                                elem%Mortar_Type(i)    = 2
                                elem%face(i,2,1)   = -4
                                elem%face(i,3,1)   = neigh(1)%p%Element_ID
                                if (i==1) elem%face(i,3,2) = 6
                                if (i==2) elem%face(i,3,2) = 4
                                if (i==3) elem%face(i,3,2) = 5
                                if (i==4) elem%face(i,3,2) = 2
                                if (i==5) elem%face(i,3,2) = 3
                                if (i==6) elem%face(i,3,2) = 1
                                Number_SlaveFaces = Number_SlaveFaces + 1

                            end if

                        else   !--- big mortar master ---

                            if (nn /= 4) call reporterror(MODname// &
                                ': get_faces_connection: mortar face without exactly 4 slave neighbours.')

                            elem%Mortar_Type(i) = 1
                            elem%face(i,2,1) = -3

                            ! CGNS mortar child reordering. get_neighbors
                            ! returns the 4 slaves in increasing axis order;
                            ! CGNS defines Mortarpos in the frame where p x q
                            ! is the outward normal, which differs on three
                            ! faces:
                            !
                            !    ii=1 (Eta+)  : swap [1<->2] and [3<->4]
                            !    ii=4 (Xi-)   : swap [2<->3]
                            !    ii=6 (Zeta-) : swap [2<->3]
                            !    others       : frames match

                            ! same for all 4 children
                            if (i==1) opp_fnum = 6
                            if (i==2) opp_fnum = 4
                            if (i==3) opp_fnum = 5
                            if (i==4) opp_fnum = 2
                            if (i==5) opp_fnum = 3
                            if (i==6) opp_fnum = 1

                            ! a slave with children => balance missed this face
                            do ll = 1, 4
                                if (associated(neigh(ll)%p%child)) &
                                    write(*,*) 'WARNING: mortar slave is not a leaf, Element_ID=', neigh(ll)%p%Element_ID
                                buf_eID(ll)  = neigh(ll)%p%Element_ID
                                buf_fnum(ll) = opp_fnum
                            end do

                            select case (ii)
                                case (1)       ! Eta+  : p=-xi   -> swap 1<->2 and 3<->4
                                    cgns_order = [2, 1, 4, 3]
                                case (4)       ! Xi-   : p=+zeta -> swap 2<->3
                                    cgns_order = [1, 3, 2, 4]
                                case (6)       ! Zeta- : p=+eta  -> swap 2<->3
                                    cgns_order = [1, 3, 2, 4]
                                case default   ! Eta-, Xi+, Zeta+: frames match
                                    cgns_order = [1, 2, 3, 4]
                            end select

                            do ll = 1, 4
                                elem%face(i, 2+ll, 1) = buf_eID(cgns_order(ll))
                                elem%face(i, 2+ll, 2) = buf_fnum(cgns_order(ll))
                            end do


                            n_hdf5   = n_hdf5 + 4
                            Number_MasterFaces = Number_MasterFaces + 1

                        end if
                    end if
                end if
            end do
        end do
    end do

    my_forest%Number_Faces      = n
    my_forest%Number_Faces_HDF5 = n_hdf5 + 6*my_forest%Number_Elements
    my_forest%Number_MasterFaces    = Number_MasterFaces
    my_forest%Number_SlaveFaces     = Number_SlaveFaces

end subroutine get_faces_connection


! ---------------------------------------------------------------------------
! sort_leaves_morton
!
! Sorts each tree's leaf array in place along the Morton z-curve, by the
! integer anchors. Anchors are per tree, so each tree sorts independently
! and set_elementID's tree-by-tree numbering makes the result globally
! consistent. Heapsort, no recursion, and keys are unique.
! ---------------------------------------------------------------------------
subroutine sort_leaves_morton(my_forest)
    ! =========================
    ! Arguments
    ! =========================
    type(forest), pointer :: my_forest
    ! =========================
    ! Local variables
    ! =========================
    integer(i8), allocatable :: keys(:)
    integer :: i, n, t

    do t = 1, my_forest%numberoftrees
        n = my_forest%tree(t)%numberofleaves
        if (n <= 1) cycle

        allocate(keys(n))
        do i = 1, n
            keys(i) = morton_encode(my_forest%tree(t)%leaves(i)%p%ix, &
                                    my_forest%tree(t)%leaves(i)%p%iy, &
                                    my_forest%tree(t)%leaves(i)%p%iz)
        end do

        ! Heapsort keys ascending, carrying the leaf array along
        do i = n/2, 1, -1
            call sift_down(t, i, n)
        end do
        do i = n, 2, -1
            call swap_leaves(t, 1, i)
            call sift_down(t, 1, i-1)
        end do

        deallocate(keys)
    end do

contains

    ! Swaps entries a and b of tree t, Morton key and leaf pointer together,
    ! so the two stay in step during the sort.
    subroutine swap_leaves(t, a, b)
        integer, intent(in) :: t, a, b

        integer(i8)    :: kt
        type(leaf_ref) :: rt

        kt = keys(a);   keys(a) = keys(b);     keys(b) = kt
        rt = my_forest%tree(t)%leaves(a)
        my_forest%tree(t)%leaves(a) = my_forest%tree(t)%leaves(b)
        my_forest%tree(t)%leaves(b) = rt
    end subroutine swap_leaves

    ! Restores the max-heap property for the subtree rooted at lo, within
    ! keys(1:hi).
    subroutine sift_down(t, lo, hi)
        integer, intent(in) :: t, lo, hi

        integer :: r, c

        r = lo
        do
            c = 2*r
            if (c > hi) exit
            if (c < hi) then
                if (keys(c+1) > keys(c)) c = c + 1
            end if
            if (keys(r) >= keys(c)) exit
            call swap_leaves(t, r, c)
            r = c
        end do
    end subroutine sift_down

end subroutine sort_leaves_morton

! ---------------------------------------------------------------------------
! set_elementID
!
! Assigns global element IDs to the leaves, tree by tree, in leaf-array
! order: creation (depth-first) order by default, z-curve order if
! sort_leaves_morton was called first (morton_ordering flag of
! GenerateOcTreeMesh).
! ---------------------------------------------------------------------------
subroutine set_elementID(my_forest)
    type(forest), pointer :: my_forest
    integer :: n
    integer :: i, k

    n = 1
    do i=1, my_forest%numberoftrees
        do k = 1, my_forest%tree(i)%numberofleaves
            my_forest%tree(i)%leaves(k)%p%Element_ID = n
            my_forest%tree(i)%leaves(k)%p%forest_id = i
            n = n + 1
        end do
    end do
    my_forest%Number_Elements=n-1
end subroutine set_elementID

! ---------------------------------------------------------------------------
! get_neighbors
!
! Face neighbours of leaf 'self' in direction 1..6 (only for balanced
! trees). neigh(1:nn) returns, in order: the single same-or-coarser leaf
! (nn=1), the face-adjacent finer leaves (nn=4 under 2:1 balance), or the
! cross-tree equivalent when self touches the tree boundary. nn=0 means
! domain boundary.
! ---------------------------------------------------------------------------
subroutine get_neighbors(my_forest, direction, self, node, neigh, nn, j)
    ! =========================
    ! Arguments
    ! =========================
    type(forest), pointer :: my_forest
    integer :: direction
    type(dynamicquadtreenode), pointer :: self
    type(dynamicquadtreenode), pointer :: node
    type(leaf_ref), allocatable, intent(out) :: neigh(:)
    integer, intent(out) :: nn
    integer :: j !treeID
    ! =========================
    ! Local variables
    ! =========================
    type(dynamicquadtreenode), pointer :: root
    integer :: ind_n
    integer :: k

    nn = 0
    call neighbour_greater_or_equals(direction, self, node)
    if (associated(node)) then
        if (.not.associated(node%child)) then
            allocate(neigh(1))
            neigh(1)%p => node
            nn = 1
            return
        end if
    end if
    call neighbours_smaller_size(direction, self, node, neigh, nn)
    if (nn > 0) then
        return
    else
        call get_tree_neighbour(my_forest,direction, j, ind_n)
            if (ind_n==0) then
                return
            else
                root=>my_forest%tree(ind_n)%root
                call get_tree_face_neighbour(direction, self, root, node)
                if (.not. associated(node%child)) then
                    allocate(neigh(1))
                    neigh(1)%p => node
                    nn = 1
                else
                    allocate(neigh(4))
                    do k = 1, 4
                        neigh(k)%p => node%child(face_children(k, direction))
                    end do
                    nn = 4
                end if

            end if
    end if

end subroutine get_neighbors


! ---------------------------------------------------------------------------
! iterate_balance_tree
!
! One 2:1 balance sweep over the leaves of tree z sitting at level l, in all
! six directions. n_dir names the adjacent tree per direction, 0 when the
! face is a domain boundary, so a seam between two trees is balanced exactly
! like an interior face.
! ---------------------------------------------------------------------------
recursive subroutine iterate_balance_tree(my_forest, tree, z, l, n_dir)
    ! =========================
    ! Arguments
    ! =========================
    type(forest), pointer              :: my_forest
    type(dynamicquadtreenode), pointer :: tree
    integer, intent(in)                :: z          ! index of the tree being balanced
    integer, intent(in)                :: l          ! only leaves at this level are processed
    integer, intent(in)                :: n_dir(6)   ! adjacent-tree index per face direction (0 = none)
    ! =========================
    ! Local variables
    ! =========================
    type(dynamicquadtreenode), pointer :: current, root_nb
    integer :: i, dir, nb
    ! stand-ins for the absent neighbour tree's counters; untouched
    ! when cross_tree is .false.
    integer :: dummy_q, dummy_max

    if (.not. associated(tree%child)) then
        current => tree
        if (current%level == l) then
            do dir = 1, 6
                nb = n_dir(dir)
                if (nb /= 0) then
                    root_nb => my_forest%tree(nb)%root
                    call balance_face(dir, current, my_forest%tree(z)%numberofquads, &
                                        root_nb, my_forest%tree(nb)%numberofquads,     &
                                        .true., my_forest%tree(nb)%maxlevel)
                else
                    root_nb => null()
                    dummy_q   = 0
                    dummy_max = 1
                    call balance_face(dir, current, my_forest%tree(z)%numberofquads, &
                                        root_nb, dummy_q, .false., dummy_max)
                end if
            end do
        end if
    else
        do i = 1, Number_Children
            current => tree%child(i)
            call iterate_balance_tree(my_forest, current, z, l, n_dir)
        end do
    end if

end subroutine iterate_balance_tree

! ---------------------------------------------------------------------------
! balance_check
!
! Final intra-tree 2:1 enforcement: every leaf checks its six face
! neighbours and refines any neighbour coarser by two or more levels.
! Depth-first, so leaves created by a refinement are still visited. A refined
! neighbour is always a leaf, never an ancestor of the current position, so
! the recursion stack stays valid.
! ---------------------------------------------------------------------------
subroutine balance_check(my_forest)
    type (forest), pointer :: my_forest
    type(dynamicquadtreenode), pointer :: root
    integer :: i

    do i=1, my_forest%numberoftrees
        root => my_forest%tree(i)%root
        call balance_check_tree(root, my_forest%tree(i)%numberofquads)
    end do

end subroutine balance_check

! ---------------------------------------------------------------------------
! balance_check_tree
!
! Second pass, inside one tree: for every leaf, split any face neighbour two
! levels or more coarser until the difference is at most one. The loop
! repeats per direction because splitting can expose a new neighbour.
! ---------------------------------------------------------------------------
recursive subroutine balance_check_tree(self, numquads)
    ! =========================
    ! Arguments
    ! =========================
    type(dynamicquadtreenode), pointer :: self
    integer, intent(inout) :: numquads
    ! =========================
    ! Local variables
    ! =========================
    type(dynamicquadtreenode), pointer :: node, current
    integer :: i, j

    if (associated(self%child)) then
        do i = 1, Number_Children
            current => self%child(i)
            call balance_check_tree(current, numquads)
        end do
    else
        do j = 1, 6
            call neighbour_greater_or_equals(j, self, node)
            if (associated(node)) then
                if (.not.associated(node%child)) then
                    do while (self%level-node%level .GE. 2)
                        call generate_children(node, numquads)
                        call neighbour_greater_or_equals(j, self, node)
                        if (.not. associated(node)) exit
                    end do
                end if
            end if
        end do
    end if

end subroutine balance_check_tree


! ---------------------------------------------------------------------------
! get_coordID
!
! Global corner-node numbering from exact integer anchors.
!
! Corner c of a leaf anchored at (ix,iy,iz) at level L sits at (ix,iy,iz)
! plus span*child_offset_*(c), with span = 2^(MAX_TREE_DEPTH+1-L). The tree
! grid offsets make it global across the forest.
!
! Two corners coincide exactly when their triplets are equal: integer
! arithmetic, no epsilon, no dependence on element order. IDs follow
! first-encounter order.
! ---------------------------------------------------------------------------
subroutine get_coordID (my_forest)
    ! =========================
    ! Arguments
    ! =========================
    type(forest), pointer :: my_forest
    ! =========================
    ! Local variables
    ! =========================
    integer(i8), allocatable :: kx(:), ky(:), kz(:)  ! global corner anchors
    integer, allocatable :: order(:)  ! corner indices sorted by anchor triplet
    integer, allocatable :: rep(:)    ! corner -> first corner with same anchors
    integer, allocatable :: newid(:)  ! corner -> node ID
    type(dynamicquadtreenode), pointer :: elem
    integer(i8) :: ox, oy, oz, span
    integer     :: i, j, n, c, el, it, l, idx, ncorners, first

    ncorners = 0
    do j = 1, my_forest%numberoftrees
        ncorners = ncorners + 8*my_forest%tree(j)%numberofleaves
    end do

    allocate(kx(ncorners), ky(ncorners), kz(ncorners))
    allocate(order(ncorners), rep(ncorners), newid(ncorners))

    ! pass 1: global anchor triplet of every corner, in element order. The grid
    ! offsets use the same formula as get_forest, so geometry and numbering
    ! cannot disagree.
    idx = 0
    l = 0
    do el = 1, my_forest%Grid_O
        do it = 1, my_forest%Grid_M
            do j = 1, my_forest%Grid_N
                l = l + 1
                ox = int(j - my_forest%jstar, i8)*ishft(1_i8, MAX_TREE_DEPTH)
                oy = int(it - my_forest%istar, i8)*ishft(1_i8, MAX_TREE_DEPTH)
                oz = int(el - my_forest%elstar, i8)*ishft(1_i8, MAX_TREE_DEPTH)
                do i = 1, my_forest%tree(l)%numberofleaves
                    elem => my_forest%tree(l)%leaves(i)%p
                    span = ishft(1_i8, MAX_TREE_DEPTH + 1 - elem%level)
                    do c = 1, 8
                        idx = idx + 1
                        kx(idx) = ox + elem%ix + span*child_offset_x(c)
                        ky(idx) = oy + elem%iy + span*child_offset_y(c)
                        kz(idx) = oz + elem%iz + span*child_offset_z(c)
                    end do
                end do
            end do
        end do
    end do

    ! sort corner indices by anchor triplet (heapsort, lexicographic)
    do i = 1, ncorners
        order(i) = i
    end do
    do i = ncorners/2, 1, -1
        call sift_down(i, ncorners)
    end do
    do i = ncorners, 2, -1
        call swap_order(1, i)
        call sift_down(1, i-1)
    end do

    ! each run of equal triplets is one geometric node; its representative
    ! is the smallest original corner index in the run (= first encounter)
    i = 1
    do while (i <= ncorners)
        j = i
        do while (j < ncorners)
            if (.not. same_key(order(j+1), order(i))) exit
            j = j + 1
        end do
        first = order(i)
        do c = i, j
            first = min(first, order(c))
        end do
        do c = i, j
            rep(order(c)) = first
        end do
        i = j + 1
    end do

    ! IDs in first-encounter order over the original corner sequence
    n = 0
    do i = 1, ncorners
        if (rep(i) == i) then
            n = n + 1
            newid(i) = n
        else
            newid(i) = newid(rep(i))   ! rep(i) < i: already assigned
        end if
    end do

    ! pass 2: store the IDs. The flat tree loop matches pass 1's nested
    ! el/it/j walk only because get_forest numbers trees in that nesting.
    idx = 0
    do j = 1, my_forest%numberoftrees
        do i = 1, my_forest%tree(j)%numberofleaves
            elem => my_forest%tree(j)%leaves(i)%p
            do c = 1, 8
                idx = idx + 1
                elem%Corner_Node_ID(c) = newid(idx)
            end do
        end do
    end do

    deallocate(kx, ky, kz, order, rep, newid)

    my_forest%Number_Nodes=n

 contains

    ! Lexicographic (kx,ky,kz) comparison of two corner indices.
    logical function keyless(a, b)
        integer, intent(in) :: a, b

        if (kx(a) /= kx(b)) then
            keyless = kx(a) < kx(b)
        else if (ky(a) /= ky(b)) then
            keyless = ky(a) < ky(b)
        else
            keyless = kz(a) < kz(b)
        end if
    end function keyless

    ! True when corners a and b carry the same integer anchor triplet, so
    ! they are the same physical point.
    logical function same_key(a, b)
        integer, intent(in) :: a, b

        same_key = kx(a) == kx(b) .and. ky(a) == ky(b) .and. kz(a) == kz(b)
    end function same_key


    ! Swaps entries a and b of the permutation being sorted.
    subroutine swap_order(a, b)
        integer, intent(in) :: a, b
        integer :: t

        t = order(a); order(a) = order(b); order(b) = t
    end subroutine swap_order

    ! Restores the max-heap property for the subtree rooted at lo, within
    ! order(1:hi).
    subroutine sift_down(lo, hi)
        integer, intent(in) :: lo, hi

        integer :: r, s

        r = lo
        do
            s = 2*r
            if (s > hi) exit
            if (s < hi) then
                if (keyless(order(s), order(s+1))) s = s + 1
            end if
            if (.not. keyless(order(r), order(s))) exit
            call swap_order(r, s)
            r = s
        end do
    end subroutine sift_down

end subroutine get_coordID

end module OcTreeMeshModule