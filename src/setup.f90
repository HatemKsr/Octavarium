!
!////////////////////////////////////////////////////////////////////////////////
!
!     setup
!     -----
!
!     Reads settings.ini into a config_type. Every field carries a default,
!     so a file that omits a key still runs.
!     -------------
!
!
!////////////////////////////////////////////////////////////////////////////////
!
module setup

    use precision, only:               &
    ! Imported Parameters:
    wp

    use constants, only:               &
    LENGTH, &
    DIM

    use utilities, only:               &
    reporterror,                       &
    freeunit

    implicit none

    !   Local (i.e. private) Declarations:
    private  ! The default

    character(*), parameter ::         &
    MODname = 'setup'                         ! Local module label

    !   Global Procedures:
    public ::           &
        loadSetup,      &
        config_type

    ! Everything read from settings.ini, bundled so new options don't keep
    ! growing loadSetup's argument list. Every field carries a default, so a
    ! settings.ini that omits a key still runs.
    type :: config_type
        character(LENGTH) :: surfaceFilename       = ''
        character(LENGTH) :: octmeshFilename       = ''
        logical           :: write_vtk             = .true.
        logical           :: write_hdf5            = .true.
        ! .vtk format: ASCII by default, binary (big-endian) if .true.,
        ! same mesh, ~4x smaller. Does not affect the HDF5 output.
        logical           :: vtk_binary            = .false.
        integer           :: max_points_per_octant = 1
        logical           :: save_mesh             = .false.
        logical           :: reload_mesh           = .false.
        character(LENGTH) :: mesh_checkpoint_Filename = 'forest.oct'
        ! A leaf touching a vertex at or above curvature_angle_threshold_deg
        ! keeps splitting by cell size down to curvature_max_cell_size. A size
        ! of 0 or less means unset.
        logical  :: enable_curvature_refinement   = .false.
        real(wp) :: curvature_angle_threshold_deg = 15.0_wp
        real(wp) :: curvature_max_cell_size       = 0.0_wp
        ! Splits triangles with curved edge midpoints until every edge is at
        ! most upsample_max_edge_length, before curvature or the octree see
        ! the mesh. The right length depends on the geometry, so 0 or less
        ! means unset and the STL is used as loaded.
        logical  :: enable_stl_upsampling         = .false.
        real(wp) :: upsample_max_edge_length      = 0.0_wp
        ! Any length parameter enabled but left unset is then derived from the
        ! STL's own edge lengths and printed, instead of being skipped with a
        ! warning. An explicit value always wins.
        logical  :: auto_scale_defaults           = .false.
        ! .true. bisects only the edges over the threshold, .false. splits all
        ! three at once. On an anisotropic tessellation that is the difference
        ! between linear and 4^levels growth.
        logical  :: upsample_adaptive_split       = .false.
        ! Splits every cell whose box overlaps a triangle down to
        ! intersection_max_cell_size. This is the coverage the density
        ! criterion cannot give. 0 or less means unset.
        logical  :: enable_intersection_refinement = .false.
        real(wp) :: intersection_max_cell_size     = 0.0_wp
        ! Extra root trees on each side of the master, along +x/-x, +y/-y,
        ! +z/-z. All six at zero gives a single tree holding the geometry.
        integer :: trees_xp = 0
        integer :: trees_xm = 0
        integer :: trees_yp = 0
        integer :: trees_ym = 0
        integer :: trees_zp = 0
        integer :: trees_zm = 0
        ! Resolution floor for the whole forest, master included. Can only
        ! add cells.
        integer :: min_refinement_level = 0
        ! Multiplies the HDF5 node coordinates only, the VTK stays raw.
        real(wp) :: scale = 1.0_wp
        ! Derived, never a settings.ini key. main.f90 sets it to half the
        ! upsampling target: real samples are never closer, so anything below
        ! is noise and resolving it only burns elements through 2:1 balance.
        real(wp) :: density_min_cell_size         = 0.0_wp
    end type config_type

contains

! ---------------------------------------------------------------------------
! loadSetup
!
! Reads the INI namelist into cfg. Locals are primed from cfg's defaults
! before the read, so an omitted key keeps its default.
! ---------------------------------------------------------------------------
subroutine loadSetup(settings, cfg)
    ! =========================
    ! Arguments
    ! =========================
    character(*),      intent(in)  :: settings
    type(config_type), intent(out) :: cfg
    ! =========================
    ! Local variables
    ! =========================
    integer           :: unit
    integer           :: ierr
    integer           :: dotpos
    character(LENGTH) :: folder
    character(LENGTH) :: surface_Filename
    character(LENGTH) :: octmesh_Filename
    logical           :: write_vtk
    logical           :: write_hdf5
    logical           :: vtk_binary
    integer           :: max_points_per_octant
    logical           :: save_mesh
    logical           :: reload_mesh
    character(LENGTH) :: mesh_checkpoint_Filename
    logical           :: enable_curvature_refinement
    real(wp)          :: curvature_angle_threshold_deg
    real(wp)          :: curvature_max_cell_size
    logical           :: enable_stl_upsampling
    real(wp)          :: upsample_max_edge_length
    logical           :: auto_scale_defaults
    logical           :: upsample_adaptive_split
    logical           :: enable_intersection_refinement
    real(wp)          :: intersection_max_cell_size
    integer           :: trees_xp, trees_xm
    integer           :: trees_yp, trees_ym
    integer           :: trees_zp, trees_zm
    integer           :: min_refinement_level
    real(wp)          :: scale
    !   Namelist: defaults are set on the locals below *before* the read, so
    !   a settings.ini that omits any field silently keeps that field's
    !   default (see config_type's defaults, which these mirror).

    namelist /INI/ folder, surface_Filename, octmesh_Filename,     &
                   write_vtk, write_hdf5, vtk_binary,              &
                   max_points_per_octant,   &
                   save_mesh, reload_mesh, mesh_checkpoint_Filename, &
                   enable_curvature_refinement,                     &
                   curvature_angle_threshold_deg,                   &
                   curvature_max_cell_size,                         &
                   enable_stl_upsampling,                           &
                   upsample_max_edge_length,                        &
                   auto_scale_defaults,                             &
                   upsample_adaptive_split,                         &
                   enable_intersection_refinement,                  &
                   intersection_max_cell_size,                      &
                   trees_xp, trees_xm, trees_yp, trees_ym,          &
                   trees_zp, trees_zm,                              &
                   min_refinement_level, scale


    folder                    = ''
    surface_Filename          = ''
    octmesh_Filename          = ''
    write_vtk                 = cfg%write_vtk
    write_hdf5                = cfg%write_hdf5
    vtk_binary                = cfg%vtk_binary
    max_points_per_octant     = cfg%max_points_per_octant
    save_mesh                 = cfg%save_mesh
    reload_mesh                = cfg%reload_mesh
    mesh_checkpoint_Filename  = cfg%mesh_checkpoint_Filename
    enable_curvature_refinement   = cfg%enable_curvature_refinement
    curvature_angle_threshold_deg = cfg%curvature_angle_threshold_deg
    curvature_max_cell_size        = cfg%curvature_max_cell_size
    enable_stl_upsampling         = cfg%enable_stl_upsampling
    upsample_max_edge_length      = cfg%upsample_max_edge_length
    auto_scale_defaults           = cfg%auto_scale_defaults
    upsample_adaptive_split       = cfg%upsample_adaptive_split
    enable_intersection_refinement = cfg%enable_intersection_refinement
    intersection_max_cell_size     = cfg%intersection_max_cell_size
    trees_xp                       = cfg%trees_xp
    trees_xm                       = cfg%trees_xm
    trees_yp                       = cfg%trees_yp
    trees_ym                       = cfg%trees_ym
    trees_zp                       = cfg%trees_zp
    trees_zm                       = cfg%trees_zm
    min_refinement_level           = cfg%min_refinement_level
    scale                          = cfg%scale

    unit = freeunit()

    open(unit, file=settings, iostat=ierr)
    if (ierr /= 0) then
        call reporterror(MODname//': loadSetup reports: &
                         &"open" did not execute correctly.')
    end if

    read(unit, nml=INI, iostat=ierr)
    if (ierr /= 0) then
        call reporterror(MODname//': loadSetup reports: &
                         &"read" did not execute correctly.')
    end if

    close(unit, iostat=ierr)
    if (ierr /= 0) then
        call reporterror(MODname//': loadSetup reports: &
                         &"close" did not execute correctly.')
    end if

    ! 'folder' locates the input STL only; outputs go to the working dir.
    cfg%surfaceFilename          = trim(folder)//surface_Filename
    ! Output HDF5 name defaults to the STL base name + .h5 when left blank.
    if (len_trim(octmesh_Filename) == 0) then
        dotpos = index(surface_Filename, '.', back=.true.)
        if (dotpos > 1) then
            cfg%octmeshFilename = surface_Filename(1:dotpos-1)//'.h5'
        else
            cfg%octmeshFilename = trim(surface_Filename)//'.h5'
        end if
    else
        cfg%octmeshFilename = trim(octmesh_Filename)
    end if
    cfg%write_vtk                = write_vtk
    cfg%write_hdf5               = write_hdf5
    cfg%vtk_binary               = vtk_binary
    cfg%max_points_per_octant    = max_points_per_octant
    cfg%save_mesh                = save_mesh
    cfg%reload_mesh              = reload_mesh
    cfg%mesh_checkpoint_Filename = mesh_checkpoint_Filename
    cfg%enable_curvature_refinement   = enable_curvature_refinement
    cfg%curvature_angle_threshold_deg = curvature_angle_threshold_deg
    cfg%curvature_max_cell_size       = curvature_max_cell_size
    cfg%enable_stl_upsampling         = enable_stl_upsampling
    cfg%upsample_max_edge_length      = upsample_max_edge_length
    cfg%auto_scale_defaults           = auto_scale_defaults
    cfg%upsample_adaptive_split       = upsample_adaptive_split
    cfg%enable_intersection_refinement = enable_intersection_refinement
    cfg%intersection_max_cell_size     = intersection_max_cell_size
    cfg%trees_xp                       = trees_xp
    cfg%trees_xm                       = trees_xm
    cfg%trees_yp                       = trees_yp
    cfg%trees_ym                       = trees_ym
    cfg%trees_zp                       = trees_zp
    cfg%trees_zm                       = trees_zm
    cfg%min_refinement_level           = min_refinement_level
    cfg%scale                          = scale

end subroutine loadSetup

end module setup
