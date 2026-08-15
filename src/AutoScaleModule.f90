!
!////////////////////////////////////////////////////////////////////////////////
!
!     AutoScaleModule
!     ---------------
!
!     Derives defaults for the two length parameters that have no safe
!     universal value, upsample_max_edge_length and curvature_max_cell_size,
!     by measuring the STL's own edge lengths rather than asking the user for
!     an absolute number. A fraction of the bounding box would ignore the
!     local scale already present in the tessellation.
!
!     Every measure here sorts the edge lengths and takes a lower median at a
!     fixed index, so the result does not depend on the sort algorithm.
!
!////////////////////////////////////////////////////////////////////////////////
!
module AutoScaleModule

    use precision, only: &
    ! Imported Parameters:
    wp

    use constants, only: &
    ! Imported Parameters:
    DIM

    use GridDataClass, only: &
    ! Imported Types:
    element_type

    implicit none

    private

    public :: auto_upsample_max_edge_length, auto_curvature_max_cell_size, &
              total_surface_area

contains

! ---------------------------------------------------------------------------
! auto_upsample_max_edge_length
!
! Median, over the triangles, of each triangle's shortest positive edge. Not
! the median of all edges: on an anisotropic tessellation that one is
! dominated by the long edges and would leave fine refinement rings with
! coarse gaps between them. Median and not minimum, so a degenerate sliver
! cannot drag the target down. Returns 0 when no triangle has a positive
! edge, and the caller falls back.
! ---------------------------------------------------------------------------
function auto_upsample_max_edge_length(points, elements) result(median_len)
    ! =========================
    ! Arguments
    ! =========================
    real(wp), intent(in)           :: points(:,:)
    type(element_type), intent(in) :: elements(:)
    real(wp)                       :: median_len
    ! =========================
    ! Local variables
    ! =========================
    real(wp), allocatable :: lengths(:)
    integer :: ntri, t, n, ia, ib, ic
    real(wp) :: lab, lbc, lca, lmin

    ntri = size(elements)
    allocate(lengths(ntri))
    n = 0

    do t = 1, ntri
        ia = elements(t)%vertex(1)
        ib = elements(t)%vertex(2)
        ic = elements(t)%vertex(3)
        lab = edge_length(points(ia,:), points(ib,:))
        lbc = edge_length(points(ib,:), points(ic,:))
        lca = edge_length(points(ic,:), points(ia,:))
        ! shortest POSITIVE edge: zero-length edges (degenerate slivers,
        ! seen in real CAD exports) carry no scale information
        lmin = 0.0_wp
        if (lab > 0.0_wp) lmin = lab
        if (lbc > 0.0_wp .and. (lmin == 0.0_wp .or. lbc < lmin)) lmin = lbc
        if (lca > 0.0_wp .and. (lmin == 0.0_wp .or. lca < lmin)) lmin = lca
        if (lmin > 0.0_wp) then
            n = n + 1
            lengths(n) = lmin
        end if
    end do

    median_len = lower_median(lengths, n)

end function auto_upsample_max_edge_length

! ---------------------------------------------------------------------------
! auto_curvature_max_cell_size
!
! Half the median length of the edges touching a flagged vertex, one whose
! curvature reaches the threshold. Only those edges are measured, because
! curved regions are often tessellated much finer than the rest and a global
! statistic misses it. The half guarantees one extra octree level there,
! since the density criterion alone already reaches the local edge length.
! Returns 0 when nothing is flagged.
! ---------------------------------------------------------------------------
function auto_curvature_max_cell_size(points, elements, curvature_deg, &
                                      curvature_angle_threshold_deg) result(cell_size)
    ! =========================
    ! Arguments
    ! =========================
    real(wp), intent(in)           :: points(:,:)
    type(element_type), intent(in) :: elements(:)
    real(wp), intent(in)           :: curvature_deg(:)
    real(wp), intent(in)           :: curvature_angle_threshold_deg
    real(wp)                       :: cell_size
    ! =========================
    ! Local variables
    ! =========================
    real(wp), allocatable :: lengths(:)
    integer :: ntri, t, n, ia, ib, ic
    logical :: fa, fb, fc
    real(wp) :: l

    ntri = size(elements)
    allocate(lengths(3*ntri))
    n = 0

    do t = 1, ntri
        ia = elements(t)%vertex(1)
        ib = elements(t)%vertex(2)
        ic = elements(t)%vertex(3)
        fa = curvature_deg(ia) >= curvature_angle_threshold_deg
        fb = curvature_deg(ib) >= curvature_angle_threshold_deg
        fc = curvature_deg(ic) >= curvature_angle_threshold_deg

        if (fa .or. fb) then
            l = edge_length(points(ia,:), points(ib,:))
            if (l > 0.0_wp) then
                n = n + 1
                lengths(n) = l
            end if
        end if
        if (fb .or. fc) then
            l = edge_length(points(ib,:), points(ic,:))
            if (l > 0.0_wp) then
                n = n + 1
                lengths(n) = l
            end if
        end if
        if (fc .or. fa) then
            l = edge_length(points(ic,:), points(ia,:))
            if (l > 0.0_wp) then
                n = n + 1
                lengths(n) = l
            end if
        end if
    end do

    cell_size = 0.5_wp * lower_median(lengths, n)

end function auto_curvature_max_cell_size

! ---------------------------------------------------------------------------
! total_surface_area
!
! Sum of triangle areas. Feeds the element estimate printed at STL load
! time. Informative only.
! ---------------------------------------------------------------------------
function total_surface_area(points, elements) result(area)
    ! =========================
    ! Arguments
    ! =========================
    real(wp), intent(in)           :: points(:,:)
    type(element_type), intent(in) :: elements(:)
    real(wp)                       :: area
    ! =========================
    ! Local variables
    ! =========================
    integer :: t, ia, ib, ic
    real(wp) :: u(DIM), v(DIM), cx, cy, cz

    area = 0.0_wp
    do t = 1, size(elements)
        ia = elements(t)%vertex(1)
        ib = elements(t)%vertex(2)
        ic = elements(t)%vertex(3)
        u = points(ib,:) - points(ia,:)
        v = points(ic,:) - points(ia,:)
        cx = u(2)*v(3) - u(3)*v(2)
        cy = u(3)*v(1) - u(1)*v(3)
        cz = u(1)*v(2) - u(2)*v(1)
        area = area + 0.5_wp * sqrt(cx*cx + cy*cy + cz*cz)
    end do

end function total_surface_area

! ---------------------------------------------------------------------------
! edge_length
!
! Uses sqrt(dot_product), not norm2, which may rescale internally and give
! compiler-dependent results.
! ---------------------------------------------------------------------------
pure function edge_length(a, b) result(l)
    real(wp), intent(in) :: a(DIM), b(DIM)
    real(wp) :: l

    l = sqrt(dot_product(a - b, a - b))
end function edge_length

! ---------------------------------------------------------------------------
! lower_median
!
! Sorts the first n entries ascending and takes entry (n+1)/2. For even n
! that is the lower of the two middle values: averaging would invent a length
! absent from the mesh and add a rounding step.
! ---------------------------------------------------------------------------
function lower_median(lengths, n) result(med)
    real(wp), intent(inout) :: lengths(:)
    integer, intent(in)     :: n
    real(wp) :: med

    if (n == 0) then
        med = 0.0_wp
        return
    end if
    call heapsort(lengths, n)
    med = lengths((n + 1) / 2)
end function lower_median

! ---------------------------------------------------------------------------
! heapsort
!
! In-place ascending sort of the first n entries. No recursion, no extra
! allocation.
! ---------------------------------------------------------------------------
subroutine heapsort(a, n)
    real(wp), intent(inout) :: a(:)
    integer, intent(in)     :: n
    integer :: i
    real(wp) :: tmp

    do i = n/2, 1, -1
        call sift_down(a, i, n)
    end do
    do i = n, 2, -1
        tmp  = a(1)
        a(1) = a(i)
        a(i) = tmp
        call sift_down(a, 1, i - 1)
    end do
end subroutine heapsort

! ---------------------------------------------------------------------------
! sift_down
!
! Restores the max-heap property below 'start', the sift step of the
! heapsort used by the median.
! ---------------------------------------------------------------------------
subroutine sift_down(a, start, last)
    real(wp), intent(inout) :: a(:)
    integer, intent(in)     :: start, last
    integer :: root, child
    real(wp) :: tmp

    root = start
    do
        child = 2*root
        if (child > last) exit
        if (child < last) then
            if (a(child + 1) > a(child)) child = child + 1
        end if
        if (a(child) > a(root)) then
            tmp      = a(root)
            a(root)  = a(child)
            a(child) = tmp
            root     = child
        else
            exit
        end if
    end do
end subroutine sift_down

end module AutoScaleModule
