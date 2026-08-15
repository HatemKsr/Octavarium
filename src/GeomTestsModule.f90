!
!////////////////////////////////////////////////////////////////////////////////
!
!     GeomTestsModule
!     ---------------
!
!     Geometric predicates for the intersection-driven refinement. Triangle
!     against box is the separating-axis test of Akenine-Moller, 2001: nine
!     edge-cross axes, the three box axes, and the triangle plane.
!
!     The comparison order and the early exits are fixed on purpose. At an
!     exact tangency a single flipped comparison would split a cell on one
!     side and not the other, so the outcome must not drift with how the
!     compiler reorders the arithmetic.
!
!////////////////////////////////////////////////////////////////////////////////
!
module GeomTestsModule

    use precision, only: &
    ! Imported Parameters:
    wp

    use constants, only: &
    ! Imported Parameters:
    DIM

    implicit none

    private

    public :: tri_box_overlap

contains

! ---------------------------------------------------------------------------
! tri_box_overlap
!
! True when triangle (A,B,C) overlaps the axis-aligned box given by its
! centre and half-sizes. Touching counts as overlap, which errs towards
! refining, the safe direction here.
! ---------------------------------------------------------------------------
function tri_box_overlap(center, halfsize, A, B, C) result(overlap)
    ! =========================
    ! Arguments
    ! =========================
    real(wp), intent(in) :: center(DIM), halfsize(DIM)
    real(wp), intent(in) :: A(DIM), B(DIM), C(DIM)
    logical              :: overlap
    ! =========================
    ! Local variables
    ! =========================
    real(wp) :: v0(DIM), v1(DIM), v2(DIM)
    real(wp) :: e0(DIM), e1(DIM), e2(DIM)
    real(wp) :: hx, hy, hz
    real(wp) :: p0, p1, p2, lo, hi, rad, fex, fey, fez
    real(wp) :: n(DIM)

    overlap = .false.

    ! move the box to the origin
    v0 = A - center
    v1 = B - center
    v2 = C - center

    e0 = v1 - v0
    e1 = v2 - v1
    e2 = v0 - v2

    hx = halfsize(1)
    hy = halfsize(2)
    hz = halfsize(3)

    ! ---- 9 edge-cross axis tests (Akenine-Moller's AXISTEST macros,
    !      written out, in a fixed statement order) ----
    fex = abs(e0(1))
    fey = abs(e0(2))
    fez = abs(e0(3))
    ! X01(e0)
    p0 = e0(3)*v0(2) - e0(2)*v0(3)
    p2 = e0(3)*v2(2) - e0(2)*v2(3)
    lo = min(p0, p2); hi = max(p0, p2)
    rad = fez*hy + fey*hz
    if (lo > rad .or. hi < -rad) return
    ! Y02(e0)
    p0 = -e0(3)*v0(1) + e0(1)*v0(3)
    p2 = -e0(3)*v2(1) + e0(1)*v2(3)
    lo = min(p0, p2); hi = max(p0, p2)
    rad = fez*hx + fex*hz
    if (lo > rad .or. hi < -rad) return
    ! Z12(e0)
    p1 = e0(2)*v1(1) - e0(1)*v1(2)
    p2 = e0(2)*v2(1) - e0(1)*v2(2)
    lo = min(p1, p2); hi = max(p1, p2)
    rad = fey*hx + fex*hy
    if (lo > rad .or. hi < -rad) return

    fex = abs(e1(1))
    fey = abs(e1(2))
    fez = abs(e1(3))
    ! X01(e1)
    p0 = e1(3)*v0(2) - e1(2)*v0(3)
    p2 = e1(3)*v2(2) - e1(2)*v2(3)
    lo = min(p0, p2); hi = max(p0, p2)
    rad = fez*hy + fey*hz
    if (lo > rad .or. hi < -rad) return
    ! Y02(e1)
    p0 = -e1(3)*v0(1) + e1(1)*v0(3)
    p2 = -e1(3)*v2(1) + e1(1)*v2(3)
    lo = min(p0, p2); hi = max(p0, p2)
    rad = fez*hx + fex*hz
    if (lo > rad .or. hi < -rad) return
    ! Z0(e1)
    p0 = e1(2)*v0(1) - e1(1)*v0(2)
    p1 = e1(2)*v1(1) - e1(1)*v1(2)
    lo = min(p0, p1); hi = max(p0, p1)
    rad = fey*hx + fex*hy
    if (lo > rad .or. hi < -rad) return

    fex = abs(e2(1))
    fey = abs(e2(2))
    fez = abs(e2(3))
    ! X2(e2)
    p0 = e2(3)*v0(2) - e2(2)*v0(3)
    p1 = e2(3)*v1(2) - e2(2)*v1(3)
    lo = min(p0, p1); hi = max(p0, p1)
    rad = fez*hy + fey*hz
    if (lo > rad .or. hi < -rad) return
    ! Y1(e2)
    p0 = -e2(3)*v0(1) + e2(1)*v0(3)
    p1 = -e2(3)*v1(1) + e2(1)*v1(3)
    lo = min(p0, p1); hi = max(p0, p1)
    rad = fez*hx + fex*hz
    if (lo > rad .or. hi < -rad) return
    ! Z12(e2)
    p1 = e2(2)*v1(1) - e2(1)*v1(2)
    p2 = e2(2)*v2(1) - e2(1)*v2(2)
    lo = min(p1, p2); hi = max(p1, p2)
    rad = fey*hx + fex*hy
    if (lo > rad .or. hi < -rad) return

    ! ---- 3 box-axis tests (AABB of the triangle vs the box) ----
    if (min(v0(1), v1(1), v2(1)) > hx .or. max(v0(1), v1(1), v2(1)) < -hx) return
    if (min(v0(2), v1(2), v2(2)) > hy .or. max(v0(2), v1(2), v2(2)) < -hy) return
    if (min(v0(3), v1(3), v2(3)) > hz .or. max(v0(3), v1(3), v2(3)) < -hz) return

    ! ---- triangle plane vs box ----
    n(1) = e0(2)*e1(3) - e0(3)*e1(2)
    n(2) = e0(3)*e1(1) - e0(1)*e1(3)
    n(3) = e0(1)*e1(2) - e0(2)*e1(1)
    overlap = plane_box_overlap(n, v0, halfsize)

end function tri_box_overlap

! ---------------------------------------------------------------------------
! plane_box_overlap
!
! Does the plane of normal 'n' through vertex 'v', both already box-centred,
! cut the box of half-sizes 'h'?
! ---------------------------------------------------------------------------
pure function plane_box_overlap(n, v, h) result(overlap)
    real(wp), intent(in) :: n(DIM), v(DIM), h(DIM)
    logical :: overlap
    real(wp) :: vmin(DIM), vmax(DIM)
    integer :: q

    do q = 1, DIM
        if (n(q) > 0.0_wp) then
            vmin(q) = -h(q) - v(q)
            vmax(q) =  h(q) - v(q)
        else
            vmin(q) =  h(q) - v(q)
            vmax(q) = -h(q) - v(q)
        end if
    end do

    overlap = .false.
    if (n(1)*vmin(1) + n(2)*vmin(2) + n(3)*vmin(3) > 0.0_wp) return
    if (n(1)*vmax(1) + n(2)*vmax(2) + n(3)*vmax(3) >= 0.0_wp) then
        overlap = .true.
    end if

end function plane_box_overlap

end module GeomTestsModule
