!
!////////////////////////////////////////////////////////////////////////////////
!
!     CurvatureModule
!     ---------------
!
!     Per-vertex curvature estimate from the raw STL, used to force extra
!     octree refinement where the surface bends rather than relying on point
!     density alone. It can only be as good as the tessellation it reads.
!
!     For each vertex, average the facet normals of the triangles touching it,
!     weighted by angle, then take the largest angle between that average and
!     any one of those facets. A flat region gives near zero, a sharp or
!     strongly curved one gives a large angle.
!
!////////////////////////////////////////////////////////////////////////////////
!
module CurvatureModule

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

    real(wp), parameter :: RAD2DEG = 180.0_wp / 3.14159265358979323846_wp

    public :: compute_vertex_curvature_deg, compute_vertex_normals

contains

! Curvature angle at every vertex, in degrees.
function compute_vertex_curvature_deg(points, elements) result(curvature_deg)
    ! =========================
    ! Arguments
    ! =========================
    real(wp), intent(in)             :: points(:,:)
    type(element_type), intent(in)   :: elements(:)
    real(wp), allocatable            :: curvature_deg(:)
    ! =========================
    ! Local variables
    ! =========================
    integer  :: nverts, t, iv, j
    real(wp) :: n(DIM), vn(DIM)
    real(wp) :: c_dot, angle_deg, best
    real(wp), allocatable :: facet_normal(:,:)
    real(wp), allocatable :: w3(:,:)
    real(wp), allocatable :: vertex_normal(:,:)
    integer,  allocatable :: xadj(:), tri_of(:), corner_of(:)

    nverts = size(points, dim=1)

    allocate(curvature_deg(nverts))
    curvature_deg = 0.0_wp

    ! Vertex to incident triangles, then the smoothed vertex normals. Both
    ! steps are race-free and give the same result on any thread count.
    call build_vertex_tri_csr(elements, nverts, xadj, tri_of, corner_of)
    call facet_normals_and_weights(points, elements, facet_normal, w3)
    call smoothed_vertex_normals(xadj, tri_of, corner_of, facet_normal, w3, &
                                 vertex_normal)

    ! Largest angle between each vertex normal and its incident facets. One
    ! output slot per iteration, and max ignores order, so this is safe in
    ! parallel.
    !$omp parallel do schedule(static) default(none)             &
    !$omp   shared(nverts, xadj, tri_of, facet_normal,           &
    !$omp          vertex_normal, curvature_deg)                 &
    !$omp   private(iv, j, t, n, vn, c_dot, angle_deg, best)
    do iv = 1, nverts
        vn = vertex_normal(iv, :)
        if (is_zero(vn)) cycle

        best = 0.0_wp
        do j = xadj(iv), xadj(iv + 1) - 1
            t = tri_of(j)
            n = facet_normal(t, :)
            if (is_zero(n)) cycle

            c_dot = max(-1.0_wp, min(1.0_wp, dot_product(n, vn)))
            angle_deg = acos(c_dot) * RAD2DEG
            best = max(best, angle_deg)
        end do
        curvature_deg(iv) = best
    end do
    !$omp end parallel do

end function compute_vertex_curvature_deg

! ---------------------------------------------------------------------------
! compute_vertex_normals
!
! The smoothed vertex normal on its own, for callers that want the normal
! rather than the curvature. UpsampleModule uses it to curve subdivided edges
! toward the surface instead of cutting corners.
! ---------------------------------------------------------------------------
function compute_vertex_normals(points, elements) result(vertex_normal)
    real(wp), intent(in)             :: points(:,:)
    type(element_type), intent(in)   :: elements(:)
    ! Result:
    real(wp), allocatable            :: vertex_normal(:,:)

    real(wp), allocatable :: facet_normal(:,:)
    real(wp), allocatable :: w3(:,:)
    integer,  allocatable :: xadj(:), tri_of(:), corner_of(:)
    ! Same two-phase build as compute_vertex_curvature_deg.

    call build_vertex_tri_csr(elements, size(points, dim=1), &
                              xadj, tri_of, corner_of)
    call facet_normals_and_weights(points, elements, facet_normal, w3)
    call smoothed_vertex_normals(xadj, tri_of, corner_of, facet_normal, w3, &
                                 vertex_normal)

end function compute_vertex_normals

! ---------------------------------------------------------------------------
! build_vertex_tri_csr
!
! Which triangles touch each vertex, stored flat: vertex iv owns entries
! xadj(iv) to xadj(iv+1)-1, and entry j names triangle tri_of(j), corner
! corner_of(j). Built in two integer passes, count then fill, so the entries
! come out sorted by triangle. That fixed order is what makes the float sums
! in smoothed_vertex_normals reproducible on any thread count.
! ---------------------------------------------------------------------------
subroutine build_vertex_tri_csr(elements, nverts, xadj, tri_of, corner_of)
    ! =========================
    ! Arguments
    ! =========================
    type(element_type), intent(in)     :: elements(:)
    integer, intent(in)                :: nverts
    integer, allocatable, intent(out)  :: xadj(:), tri_of(:), corner_of(:)
    ! =========================
    ! Local variables
    ! =========================
    integer :: ntri, t, k, iv
    integer, allocatable :: cursor(:)

    ntri = size(elements)

    allocate(xadj(nverts + 1))
    xadj = 0
    do t = 1, ntri
        do k = 1, 3
            iv = elements(t)%vertex(k)
            xadj(iv + 1) = xadj(iv + 1) + 1
        end do
    end do
    xadj(1) = 1
    do iv = 1, nverts
        xadj(iv + 1) = xadj(iv + 1) + xadj(iv)
    end do

    allocate(tri_of(3 * ntri))
    allocate(corner_of(3 * ntri))
    allocate(cursor(nverts))
    cursor = xadj(1:nverts)
    do t = 1, ntri
        do k = 1, 3
            iv = elements(t)%vertex(k)
            tri_of(cursor(iv))    = t
            corner_of(cursor(iv)) = k
            cursor(iv) = cursor(iv) + 1
        end do
    end do

end subroutine build_vertex_tri_csr

! ---------------------------------------------------------------------------
! facet_normals_and_weights
!
! Facet normal and the three corner angle weights of every triangle, each
! written to its own slot indexed by t, so no race and no order dependence.
! This is where the flops are: one cross, one sqrt, three acos. A degenerate
! triangle stores zeros and is skipped downstream.
! ---------------------------------------------------------------------------
subroutine facet_normals_and_weights(points, elements, facet_normal, w3)
    ! =========================
    ! Arguments
    ! =========================
    real(wp), intent(in)               :: points(:,:)
    type(element_type), intent(in)     :: elements(:)
    real(wp), allocatable, intent(out) :: facet_normal(:,:)
    real(wp), allocatable, intent(out) :: w3(:,:)
    ! =========================
    ! Local variables
    ! =========================
    integer  :: ntri, t, ia, ib, ic
    real(wp) :: A(DIM), B(DIM), C(DIM), n(DIM)

    ntri = size(elements)

    allocate(facet_normal(ntri, DIM))
    facet_normal = 0.0_wp
    allocate(w3(ntri, 3))
    w3 = 0.0_wp

    !$omp parallel do schedule(static) default(none)             &
    !$omp   shared(ntri, points, elements, facet_normal, w3)     &
    !$omp   private(t, ia, ib, ic, A, B, C, n)
    do t = 1, ntri
        ia = elements(t)%vertex(1)
        ib = elements(t)%vertex(2)
        ic = elements(t)%vertex(3)
        A  = points(ia, :)
        B  = points(ib, :)
        C  = points(ic, :)

        n = normalized(cross(B - A, C - A))
        facet_normal(t, :) = n
        if (is_zero(n)) cycle   ! degenerate (zero-area) triangle: no reliable normal

        w3(t, 1) = angle_at(A, B, C)
        w3(t, 2) = angle_at(B, C, A)
        w3(t, 3) = angle_at(C, A, B)
    end do
    !$omp end parallel do

end subroutine facet_normals_and_weights

! ---------------------------------------------------------------------------
! smoothed_vertex_normals
!
! Gathers the weighted facet normals per vertex, in ascending (triangle,
! corner) order. The addition sequence is fixed, so the sum is identical on
! any thread count, and each iteration owns its output slot.
! ---------------------------------------------------------------------------
subroutine smoothed_vertex_normals(xadj, tri_of, corner_of, facet_normal, &
                                   w3, vertex_normal)
    ! =========================
    ! Arguments
    ! =========================
    integer, intent(in)                :: xadj(:), tri_of(:), corner_of(:)
    real(wp), intent(in)               :: facet_normal(:,:)
    real(wp), intent(in)               :: w3(:,:)
    real(wp), allocatable, intent(out) :: vertex_normal(:,:)
    ! =========================
    ! Local variables
    ! =========================
    integer  :: nverts, iv, j, t
    real(wp) :: acc(DIM), n(DIM)

    nverts = size(xadj) - 1
    allocate(vertex_normal(nverts, DIM))

!$omp parallel do schedule(static) default(none)             &
!$omp   shared(nverts, xadj, tri_of, corner_of,              &
!$omp          facet_normal, w3, vertex_normal)              &
!$omp   private(iv, j, t, acc, n)
    do iv = 1, nverts
        acc = 0.0_wp
        do j = xadj(iv), xadj(iv + 1) - 1
            t = tri_of(j)
            n = facet_normal(t, :)
            if (is_zero(n)) cycle

            acc = acc + n * w3(t, corner_of(j))
        end do
        vertex_normal(iv, :) = normalized(acc)
    end do
!$omp end parallel do

end subroutine smoothed_vertex_normals

! Cross product of two 3-vectors.
pure function cross(a, b) result(c)
    real(wp), intent(in) :: a(DIM), b(DIM)
    real(wp) :: c(DIM)

    c(1) = a(2)*b(3) - a(3)*b(2)
    c(2) = a(3)*b(1) - a(1)*b(3)
    c(3) = a(1)*b(2) - a(2)*b(1)
end function cross

! ---------------------------------------------------------------------------
! normalized
!
! Unit vector, or the zero vector when the norm is at or below machine
! epsilon. Callers must check is_zero before trusting the result as
! a direction.
! ---------------------------------------------------------------------------
pure function normalized(a) result(u)
    real(wp), intent(in) :: a(DIM)
    real(wp) :: u(DIM)
    real(wp) :: n

    n = sqrt(dot_product(a, a))
    if (n <= epsilon(1.0_wp)) then
        u = 0.0_wp
    else
        u = a / n
    end if
end function normalized

! ---------------------------------------------------------------------------
! is_zero
!
! True when every component is exactly zero, the marker normalized
! returns for a degenerate input.
! ---------------------------------------------------------------------------
pure function is_zero(a) result(z)
    real(wp), intent(in) :: a(DIM)
    logical :: z

    z = all(a == 0.0_wp)
end function is_zero

! ---------------------------------------------------------------------------
! angle_at
!
! Angle at vertex 'p' subtended by its two neighbours 'q' and 'r' in the
! triangle (p,q,r), in radians. Used to weight each triangle's contribution
! to a vertex's smoothed normal by how much of that vertex's local solid
! angle it actually occupies.
! ---------------------------------------------------------------------------
pure function angle_at(p, q, r) result(ang)
    real(wp), intent(in) :: p(DIM), q(DIM), r(DIM)
    real(wp) :: ang
    real(wp) :: u(DIM), v(DIM), c_dot

    u = normalized(q - p)
    v = normalized(r - p)
    c_dot = max(-1.0_wp, min(1.0_wp, dot_product(u, v)))
    ang = acos(c_dot)
end function angle_at

end module CurvatureModule
