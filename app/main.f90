!
!////////////////////////////////////////////////////////////////////////////////
!
!     main program
!     ------------
!
!     Driver: reads settings.ini, loads the STL (or a checkpoint), applies the
!     optional refinement stages (upsampling, curvature, intersection), builds
!     the octree mesh and writes it out (HDF5 + VTK).
!
!////////////////////////////////////////////////////////////////////////////////
!
program main

    use precision,        only: wp, i8
    use utilities,        only: reporterror
    use constants,        only: LENGTH
    use MortonModule,     only: MAX_TREE_DEPTH
    use setup
    use ResumeFileUtility
    use GridDataClass
    use stlFileUtility
    use OcTreeMeshModule
    use BannerModule,     only: print_banner

    ! Optional refinement stages (see settings.ini)
    use CurvatureModule,  only: compute_vertex_curvature_deg
    use UpsampleModule,   only: upsample_grid
    use AutoScaleModule,  only: auto_upsample_max_edge_length, &
                                auto_curvature_max_cell_size,  &
                                total_surface_area

    implicit none

    ! Element ordering: .false. = creation order, .true. = Morton z-curve.
    ! The mesh is the same either way; only the numbering changes.
    logical, parameter :: use_morton_ordering = .true.

    ! Section rule, same width as the startup banner.
    character(*), parameter :: RULE = &
        '  =================================================================================='

    integer           :: ierr

    ! Root cube edge (longest bounding-box extent). Every cell size the octree
    ! can produce is this length halved a whole number of times, so it is the
    ! scale every size target is measured against.
    real(wp)          :: Lroot

    ! Wall clock over the whole run.
    integer(i8)       :: t_start, t_end, t_rate

    ! Local objects:
    type(grid_type)   :: surfaceFile
    type(config_type) :: cfg
    real(wp), allocatable :: curvature_deg(:)
    logical :: curvature_requested, curvature_usable, curvature_auto
    logical :: upsample_requested, upsample_usable
    logical :: intersection_requested
    real(wp) :: auto_len, auto_size


    call system_clock(t_start, t_rate)

    ! open resume file
    ierr = open_resumefile()

    ! Startup banner
    call print_banner()

    call section('INPUT')

    ! Load setup.
    print '(a)', "  Loading settings.ini..."
    call loadsetup(settings="settings.ini", cfg=cfg)

    Lroot = 0.0_wp

    if (cfg%reload_mesh) then
        ! Mesh is coming from the checkpoint file (see GenerateOcTreeMesh
        ! below); skip STL loading entirely, but still hand over a
        ! well-defined (empty) points array.
        allocate(surfaceFile%points(0,3))
    else
        ! Load whole mesh file into memory.
        print '(a,a)', "  Loading STL surface: ", trim(cfg%surfaceFilename)
        call loadDataFile(surfaceFile, cfg%surfaceFilename)

        ! The root cube is the point cloud's bounding box squared up to a cube
        ! on its longest extent (get_firstquad). Reported because every size
        ! target below is really a fraction of it.
        Lroot = root_side(surfaceFile%points)
        block
            real(wp) :: ext(3)
            ext = maxval(surfaceFile%points, dim=1) - minval(surfaceFile%points, dim=1)
            print '(a,a,a,a,a,a)', "  Bounding box       : ", &
                trim(num(ext(1))), " x ", trim(num(ext(2))), " x ", trim(num(ext(3)))
            print '(a,a)',         "  Root cube edge     : ", trim(num(Lroot))
        end block

        ! Print the STL's measured scale, matching settings.ini values, and
        ! a rough element-count estimate (8*A/h^2). Informative only.
        block
            real(wp) :: fine, area, h_half, h_full
            fine = auto_upsample_max_edge_length(surfaceFile%points, surfaceFile%elements)
            area = total_surface_area(surfaceFile%points, surfaceFile%elements)
            if (fine > 0.0_wp .and. area > 0.0_wp) then
                h_half = 0.5_wp * fine
                h_full = fine
                call section('SUGGESTED SETTINGS FOR THIS STL')
                print '(a,a)', "  Tessellation scale (median shortest triangle edge) : ", &
                    trim(num(fine))
                print '(a,a)', "  Total surface area                                 : ", &
                    trim(num(area))
                print *
                print '(a)', "  - embedded (recommended):"
                print '(a)', "        enable_intersection_refinement = .true."
                print '(a,a)', "        intersection_max_cell_size     = ", trim(num(h_half))
                call estimate_line(h_half, area)
                print *
                print '(a,a)', "  - lighter: use ", trim(num(h_full))
                call estimate_line(h_full, area)
                print *
                print '(a)', "  - curved/sharp geometry: add "// &
                    "enable_curvature_refinement = .true."
            end if
        end block
    end if

    call section('REFINEMENT CRITERIA')

    ! Density has no on/off switch, it is always active and can only be
    ! neutralised with a large value. Stated here because it is the one
    ! criterion that otherwise never announces itself.
    print '(a,i0,a)', "  Density        : ON (always) -- split while an octant holds more than ", &
        cfg%max_points_per_octant, " point(s)"

    ! Off by default. Unset (<= 0): derive from the STL's edge-length
    ! distribution if auto_scale_defaults is on, else use the raw STL.
    upsample_requested = cfg%enable_stl_upsampling .and. .not. cfg%reload_mesh

    if (upsample_requested .and. cfg%upsample_max_edge_length <= 0.0_wp &
        .and. cfg%auto_scale_defaults) then
        auto_len = auto_upsample_max_edge_length(surfaceFile%points, surfaceFile%elements)
        if (auto_len > 0.0_wp) then
            cfg%upsample_max_edge_length = auto_len
            print '(a,a)', "  Auto scale     : upsample_max_edge_length unset -- using the "// &
                "STLs tessellation scale = ", trim(num(auto_len))
        else
            print '(a)', "  Auto scale     : no usable (positive-length) edge in the STL --"
            print '(a)', "                   cannot derive upsample_max_edge_length."
        end if
    end if

    upsample_usable     = upsample_requested .and. (cfg%upsample_max_edge_length > 0.0_wp)

    if (upsample_requested .and. .not. upsample_usable) then
        print '(a)', "  Upsampling     : requested but upsample_max_edge_length unset (<= 0) --"
        print '(a)', "                   skipped this run (using the raw STL as loaded)."
    end if

    if (upsample_usable) then
        block
            integer :: ntri_before
            character(17) :: split_mode
            ntri_before = surfaceFile%no_of_elements
            if (cfg%upsample_adaptive_split) then
                split_mode = 'adaptive per-edge'
            else
                split_mode = 'uniform 1-to-4'
            end if
            ! Announced before the call, not after: upsample_grid re-runs the
            ! duplicate-point removal, which prints its own count. Announcing
            ! first keeps that line inside the upsampling report instead of
            ! dropping it, unlabelled, between two unrelated criteria.
            print '(a,a,a,i0,a,a)',                                               &
                "  Upsampling     : ON (", trim(split_mode), ") -- ", ntri_before, &
                " triangles, target max edge ", trim(num(cfg%upsample_max_edge_length))
            call upsample_grid(surfaceFile, cfg%upsample_max_edge_length, &
                               cfg%upsample_adaptive_split)
            print '(a,i0,a)', "                   -> ", &
                surfaceFile%no_of_elements, " triangles after split"
        end block
    end if

    ! Upsampling can place a point slightly off the original facet (curved
    ! PN midpoints bulge outward), so re-measure the root cube on the cloud
    ! actually handed to the mesher.
    if (upsample_usable) Lroot = root_side(surfaceFile%points)

    ! Density floor: under adaptive upsampling, legitimate points are never
    ! closer than target/2, so floor density splitting there (any closer
    ! pair is sampling noise, not real detail).
    if (upsample_usable .and. cfg%upsample_adaptive_split) then
        cfg%density_min_cell_size = 0.5_wp * cfg%upsample_max_edge_length
        print '(a,a,a)', "  Density floor  : cell size >= ", &
            trim(num(cfg%density_min_cell_size)), " (half the upsampling target)"
    end if

    curvature_requested = cfg%enable_curvature_refinement .and. .not. cfg%reload_mesh
    curvature_auto      = curvature_requested .and.                            &
                          (cfg%curvature_max_cell_size <= 0.0_wp) .and.        &
                          cfg%auto_scale_defaults

    if (curvature_requested .and. &
        (cfg%curvature_max_cell_size > 0.0_wp .or. curvature_auto)) then
        curvature_deg = compute_vertex_curvature_deg(surfaceFile%points, surfaceFile%elements)
    end if

    if (curvature_auto) then
        ! Local scale of the flagged regions themselves (half their median
        ! incident edge length, see AutoScaleModule for why a global
        ! statistic is exactly the trap to avoid here).
        auto_size = auto_curvature_max_cell_size(surfaceFile%points, surfaceFile%elements, &
                                                 curvature_deg, cfg%curvature_angle_threshold_deg)
        if (auto_size > 0.0_wp) then
            cfg%curvature_max_cell_size = auto_size
            print '(a,a)', "  Auto scale     : curvature_max_cell_size unset -- using half the "// &
                "median edge of the flagged regions = ", trim(num(auto_size))
        else
            print '(a,f0.1,a)', "  Auto scale     : no vertex reaches ", &
                cfg%curvature_angle_threshold_deg, &
                " deg -- curvature refinement would have no effect, skipped."
        end if
    end if

    curvature_usable     = curvature_requested .and. (cfg%curvature_max_cell_size > 0.0_wp)

    if (curvature_requested .and. .not. curvature_usable .and. .not. curvature_auto) then
        print '(a)', "  Curvature      : requested but curvature_max_cell_size unset (<= 0) --"
        print '(a)', "                   skipped this run (plain density-based build)."
        print '(a)', "                   To pick a value: run once without curvature, note the"
        print '(a)', "                   element count, then try a curvature_max_cell_size a few"
        print '(a)', "                   times below the meshs natural cell size and check that"
        print '(a)', "                   the element count actually increases."
    end if

    if (curvature_usable) then
        print '(a,i0,a,i0,a,f0.1,a,a)',                                          &
            "  Curvature      : ON -- ",                                         &
            count(curvature_deg >= cfg%curvature_angle_threshold_deg), "/",      &
            size(curvature_deg), " vertices >= ",                                &
            cfg%curvature_angle_threshold_deg, " deg, target cell size ",        &
            trim(num(cfg%curvature_max_cell_size))
        call report_target(cfg%curvature_max_cell_size)
    end if

    ! Intersection-driven refinement: guarantees every cell the surface
    ! crosses reaches the target size, closing the coverage holes point
    ! sampling leaves (see OcTreeMeshModule's intersection_refine).
    intersection_requested = cfg%enable_intersection_refinement .and. .not. cfg%reload_mesh
    if (intersection_requested .and. cfg%intersection_max_cell_size <= 0.0_wp &
        .and. cfg%auto_scale_defaults) then
        ! Half the fine-direction scale, matching the surface cell size the
        ! upsampling pipeline targets (its density floor is target/2).
        auto_len = 0.5_wp * auto_upsample_max_edge_length(surfaceFile%points, surfaceFile%elements)
        if (auto_len > 0.0_wp) then
            cfg%intersection_max_cell_size = auto_len
            print '(a,a)', "  Auto scale     : intersection_max_cell_size unset -- using half "// &
                "the STLs tessellation scale = ", trim(num(auto_len))
        else
            print '(a)', "  Auto scale     : no usable edge in the STL -- cannot derive"
            print '(a)', "                   intersection_max_cell_size."
        end if
    end if
    if (intersection_requested .and. cfg%intersection_max_cell_size <= 0.0_wp) then
        print '(a)', "  Intersection   : requested but intersection_max_cell_size unset (<= 0)"
        print '(a)', "                   -- skipped this run."
    end if
    if (intersection_requested .and. cfg%intersection_max_cell_size > 0.0_wp) then
        print '(a,a)', "  Intersection   : ON -- cells crossing the surface "// &
            "refined to <= ", trim(num(cfg%intersection_max_cell_size))
        call report_target(cfg%intersection_max_cell_size)
    end if

    call section('BUILDING')

    ! Build the octree mesh.
    print '(a)', "  Building the octree mesh..."
    if (curvature_usable) then
        call GenerateOcTreeMesh(points=surfaceFile%points, octmeshfilename=cfg%octmeshFilename, &
                                cfg=cfg, morton_ordering=use_morton_ordering, &
                                curvature_deg=curvature_deg, elements=surfaceFile%elements)
    else
        call GenerateOcTreeMesh(points=surfaceFile%points, octmeshfilename=cfg%octmeshFilename, &
                                cfg=cfg, morton_ordering=use_morton_ordering, &
                                elements=surfaceFile%elements)
    end if

    ! Free objects. Main-program allocatables are not auto-freed (implicit
    ! SAVE), so release them explicitly to avoid a leak per curvature run.
    if (allocated(surfaceFile%points))   deallocate(surfaceFile%points)
    if (allocated(surfaceFile%elements)) deallocate(surfaceFile%elements)
    if (allocated(curvature_deg))        deallocate(curvature_deg)

    call system_clock(t_end)

    call section('OUTPUT')
    call report_file(cfg%write_hdf5 .and. len_trim(cfg%octmeshFilename) > 0, &
                     cfg%octmeshFilename, 'HDF5 mesh')
    if (cfg%vtk_binary) then
        call report_file(cfg%write_vtk, 'forest.vtk', 'VTK (binary)')
    else
        call report_file(cfg%write_vtk, 'forest.vtk', 'VTK (ASCII)')
    end if
    call report_file(cfg%save_mesh, cfg%mesh_checkpoint_Filename, 'checkpoint')
    if (.not. (cfg%write_hdf5 .or. cfg%write_vtk .or. cfg%save_mesh)) &
        print '(a)', "  no writer enabled -- mesh built but not saved"

    print *
    block
        ! explicit width, not f0.2: the w=0 form drops the leading zero
        character(16) :: ts
        write(ts, '(f14.2)') real(t_end - t_start, wp) / real(t_rate, wp)
        print '(a,a,a)', "  Elapsed: ", trim(adjustl(ts)), " s"
    end block
    print *

    ! Termination protocol.
    ierr = close_resumefile()

contains

! ---------------------------------------------------------------------------
! Readable rendering of a length. The g0 descriptors flip to exponent form
! below 0.1, so a cell size typed as 0.02 came back as 0.2000E-1, the tool
! answering with a number the user cannot recognise as their own. Plain
! decimals here, exponent form kept only for genuine extremes.
! ---------------------------------------------------------------------------
function num(x) result(s)
    ! =========================
    ! Arguments
    ! =========================
    real(wp), intent(in) :: x
    character(24)        :: s
    ! =========================
    ! Local variables
    ! =========================
    real(wp) :: a
    integer  :: n, dot

    if (x == 0.0_wp) then
        s = '0'
        return
    end if

    a = abs(x)
    if (a >= 1.0e6_wp .or. a < 1.0e-4_wp) then
        write(s, '(es12.4)') x
        s = adjustl(s)
        return
    end if

    ! enough decimals to keep the significant digits at this magnitude
    if (a >= 1.0_wp) then
        write(s, '(f0.4)') x
    else if (a >= 1.0e-2_wp) then
        write(s, '(f0.6)') x
    else
        write(s, '(f0.8)') x
    end if

    ! the f0.x descriptors drop the leading zero for |x| < 1 (".02"), which
    ! reads as a typo rather than as a number
    if (s(1:1) == '.') then
        s = '0'//trim(s)
    else if (s(1:2) == '-.') then
        s = '-0'//trim(s(2:))
    end if

    ! drop trailing zeros, but keep one decimal so a round value reads "1.0"
    dot = index(s, '.')
    if (dot > 0) then
        n = len_trim(s)
        do while (n > dot + 1 .and. s(n:n) == '0')
            n = n - 1
        end do
        s = s(1:n)
    end if

end function num

! ---------------------------------------------------------------------------
! Byte count in the unit a human would pick.
! ---------------------------------------------------------------------------
function human_size(bytes) result(s)
    integer(i8), intent(in) :: bytes
    character(24)           :: s

    if (bytes >= 1073741824_i8) then
        write(s, '(f0.1,a)') real(bytes, wp)/1073741824.0_wp, ' GB'
    else if (bytes >= 1048576_i8) then
        write(s, '(f0.1,a)') real(bytes, wp)/1048576.0_wp, ' MB'
    else if (bytes >= 1024_i8) then
        write(s, '(f0.1,a)') real(bytes, wp)/1024.0_wp, ' KB'
    else
        write(s, '(i0,a)') bytes, ' B'
    end if
    s = adjustl(s)

end function human_size

! ---------------------------------------------------------------------------
! One line per file the run was asked to produce. Reported from the settings
! plus an inquire, so a writer that was enabled but produced nothing shows up
! instead of passing unnoticed.
! ---------------------------------------------------------------------------
subroutine report_file(written, fname, what)
    ! =========================
    ! Arguments
    ! =========================
    logical,      intent(in) :: written
    character(*), intent(in) :: fname, what
    ! =========================
    ! Local variables
    ! =========================
    logical       :: ex
    integer(i8)   :: fsize
    character(13) :: lbl
    character(30) :: fn

    if (.not. written) return

    lbl = what
    fn  = trim(fname)
    inquire(file=trim(fname), exist=ex, size=fsize)
    if (ex) then
        print '(a,a,a,a,a)', "  ", lbl, fn, "  ", trim(human_size(fsize))
    else
        print '(a,a,a,a)',   "  ", lbl, fn, "  (enabled, but no file found)"
    end if

end subroutine report_file

! ---------------------------------------------------------------------------
! Framed section header, same width as the startup banner.
! ---------------------------------------------------------------------------
subroutine section(title)
    character(*), intent(in) :: title

    print *
    print '(a)',   RULE
    print '(a,a)', '   ', title
    print '(a)',   RULE

end subroutine section

! ---------------------------------------------------------------------------
! Root cube edge: the longest of the three bounding-box extents, the quantity
! get_firstquad squares the point cloud up to. Returns 0 for an empty cloud
! (checkpoint reload), which the callers treat as "unknown".
! ---------------------------------------------------------------------------
function root_side(points) result(L)
    real(wp), intent(in) :: points(:,:)
    real(wp)             :: L

    if (size(points, dim=1) == 0) then
        L = 0.0_wp
    else
        L = maxval(maxval(points, dim=1) - minval(points, dim=1))
    end if

end function root_side

! ---------------------------------------------------------------------------
! Level a requested cell size lands on. Deliberately repeated halving rather
! than 1 + ceiling(log2(L/s)): it mirrors what the octree itself does, and on
! an exact power of two the floating-point log can land a whole level off.
! Returns MAX_TREE_DEPTH+1 when the request is below what the depth cap allows.
! ---------------------------------------------------------------------------
function level_for(L, s) result(lev)
    real(wp), intent(in) :: L, s
    integer              :: lev
    real(wp)             :: h

    h   = L
    lev = 1
    do while (h > s .and. lev <= MAX_TREE_DEPTH)
        h   = 0.5_wp * h
        lev = lev + 1
    end do

end function level_for

! ---------------------------------------------------------------------------
! Cell edge at a given level, by the same repeated halving.
! ---------------------------------------------------------------------------
function size_at(L, lev) result(h)
    real(wp), intent(in) :: L
    integer,  intent(in) :: lev
    real(wp)             :: h
    integer              :: i

    h = L
    do i = 2, lev
        h = 0.5_wp * h
    end do

end function size_at

! ---------------------------------------------------------------------------
! What a requested cell size actually becomes. The octree only bisects, so the
! request is a ceiling rounded down to L/2^(level-1): neighbouring requests
! routinely produce the very same mesh, and a request under the depth cap is
! silently truncated. Neither is visible without saying so.
! ---------------------------------------------------------------------------
subroutine report_target(s)
    real(wp), intent(in) :: s
    integer  :: lev
    real(wp) :: h

    if (Lroot <= 0.0_wp .or. s <= 0.0_wp) return

    lev = level_for(Lroot, s)
    if (lev > MAX_TREE_DEPTH) then
        h = size_at(Lroot, MAX_TREE_DEPTH)
        print '(a,i0,a)',      "                   WARNING: below the depth cap "// &
            "(MAX_TREE_DEPTH = ", MAX_TREE_DEPTH, ")"
        print '(a,a,a,i0)', "                   refinement stops at ", trim(num(h)), &
            ", coarser than requested, at level ", MAX_TREE_DEPTH
    else
        h = size_at(Lroot, lev)
        print '(a,i0,a,a)', "                   -> level ", lev, &
            ", actual cell size ", trim(num(h))
    end if

end subroutine report_target

! ---------------------------------------------------------------------------
! Element-count estimate (8*A/h^2) evaluated at the size the octree will really
! use, not the one asked for: rounding down to the ladder can make the actual
! mesh several times larger than a naive estimate at the requested size.
! ---------------------------------------------------------------------------
subroutine estimate_line(s, area)
    real(wp), intent(in) :: s, area
    integer     :: lev
    real(wp)    :: h
    integer(i8) :: n

    if (Lroot > 0.0_wp .and. s > 0.0_wp) then
        lev = min(level_for(Lroot, s), MAX_TREE_DEPTH)
        h   = size_at(Lroot, lev)
        n   = nint(8.0_wp * area / (h*h), kind=i8)
        print '(a,i0,a,a,a,i0,a)', "            -> level ", lev, &
            ", actual cell size ", trim(num(h)), "  (~", n, " elements)"
    else if (s > 0.0_wp) then
        n = nint(8.0_wp * area / (s*s), kind=i8)
        print '(a,i0,a)', "            -> ~", n, " elements"
    end if

end subroutine estimate_line

end program main
