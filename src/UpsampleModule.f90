!
!////////////////////////////////////////////////////////////////////////////////
!
!     UpsampleModule
!     --------------
!
!     Densifies a coarse STL by subdividing every triangle whose edges exceed
!     a target length, curving each new point toward the surface implied by
!     the vertex normals rather than cutting the corner (PN-triangles,
!     Vlachos et al. 2001).
!
!     The output goes back through clipRepetitions, exactly what loadDataFile
!     does to a freshly read file, so downstream stages cannot tell this from
!     a genuinely finer STL.
!
!////////////////////////////////////////////////////////////////////////////////
!
module UpsampleModule

    use precision, only: &
    ! Imported Parameters:
    wp

    use constants, only: &
    ! Imported Parameters:
    DIM

    use GridDataClass, only: &
    ! Imported Types:
    grid_type, element_type

    use preprocess, only: &
    ! Imported Procedures:
    clipRepetitions

    use CurvatureModule, only: &
    ! Imported Procedures:
    compute_vertex_normals

    implicit none

    private

    ! Recursion is bounded by max_edge_length converging geometrically (each
    ! split roughly halves the edge length), but a degenerate/zero-area
    ! input triangle never shrinks, this caps the worst case, same role
    ! as clipRepetitions' own max_split_level guard.
    integer, parameter :: MAX_UPSAMPLE_DEPTH = 20

    ! Past this angle the edge crosses a crease, not smooth curvature: the
    ! vertex normal blends two unrelated facets and the PN formula overshoots.
    ! Fixed in code, since 45 degrees of disagreement is not curvature
    ! whatever the geometry.
    real(wp), parameter :: CREASE_COS_THRESHOLD = 0.70710678118654752440_wp  ! cos(45 deg)

    ! Second, independent net. Near a crease the displacement can reach the
    ! edge length itself; capping it to a small fraction of that costs real
    ! curvature nothing and bounds the worst case.
    real(wp), parameter :: MAX_DISPLACEMENT_FRACTION = 0.001_wp

    ! No welding of near-coincident points here, on purpose. Bisecting two
    ! near-parallel edges sharing a vertex produces point rows converging on
    ! it, closer than any mesh scale and carrying no geometry. Do not snap the
    ! output to a grid to merge them: that trades the close pairs for
    ! near-degenerate slivers, whose noisy normals flood the curvature
    ! estimator with false flags. The octree side absorbs them instead,
    ! through the density floor and the MAX_TREE_DEPTH cap.

    public :: upsample_grid

    ! Output buffer of one block of the parallel loop in upsample_grid. Each
    ! block owns a contiguous ascending range of root triangles and its own
    ! buffer, never a shared output, so concatenating in block order
    ! reproduces the sequential stream whatever the thread count.
    type :: block_buf_t
        real(wp), allocatable :: buf(:,:)
        integer               :: nout = 0
    end type block_buf_t

contains

! Densifies the grid in place, then re-runs the dedup.
subroutine upsample_grid(self, max_edge_length, adaptive_split)
    ! =========================
    ! Arguments
    ! =========================
    !$ use omp_lib, only: omp_get_max_threads
    type(grid_type), intent(inout) :: self
    real(wp), intent(in)           :: max_edge_length
    ! .false. splits all three edges at once, so 4^levels growth on an
    ! anisotropic tessellation. .true. bisects only those over the threshold.
    ! Both are crack-free: the decision uses the edge's own length, which its
    ! two triangles evaluate identically.
    logical, intent(in)            :: adaptive_split
    ! =========================
    ! Local variables
    ! =========================
    real(wp), allocatable :: vertex_normal(:,:)
    real(wp), allocatable :: buf(:,:)
    real(wp), pointer     :: clipped(:,:)
    integer, allocatable  :: indexpoints(:)
    integer :: nout, t, ia, ib, ic, ntri_new, i, k
    type(block_buf_t), allocatable :: blocks(:)
    integer :: nblocks, b, lo, hi

    vertex_normal = compute_vertex_normals(self%points, self%elements)

    ! Each block owns its buffer, never a shared one whose order would follow
    ! the scheduling. Neighbours recompute shared midpoints identically, which
    ! is what makes the blocks independent.
    nblocks = 1
    !$ nblocks = omp_get_max_threads()
    allocate(blocks(nblocks))

    !$omp parallel do schedule(static, 1) default(none)               &
    !$omp   shared(blocks, nblocks, self, vertex_normal,              &
    !$omp          max_edge_length, adaptive_split)                   &
    !$omp   private(b, lo, hi, t, ia, ib, ic)
    do b = 1, nblocks
        lo = int(int(self%no_of_elements, 8) * (b - 1) / nblocks) + 1
        hi = int(int(self%no_of_elements, 8) * b / nblocks)
        allocate(blocks(b)%buf(12, DIM))   ! grows via doubling inside subdivide
        blocks(b)%nout = 0
        do t = lo, hi
            ia = self%elements(t)%vertex(1)
            ib = self%elements(t)%vertex(2)
            ic = self%elements(t)%vertex(3)
            call subdivide(self%points(ia,:), vertex_normal(ia,:), &
                           self%points(ib,:), vertex_normal(ib,:), &
                           self%points(ic,:), vertex_normal(ic,:), &
                           max_edge_length, MAX_UPSAMPLE_DEPTH, adaptive_split, &
                           blocks(b)%buf, blocks(b)%nout)
        end do
    end do
    !$omp end parallel do

    ! Ascending block order: byte for byte the sequential stream, so the
    ! first-occurrence dedup numbering downstream is untouched.
    nout = 0
    do b = 1, nblocks
        nout = nout + blocks(b)%nout
    end do
    allocate(buf(nout, DIM))
    nout = 0
    do b = 1, nblocks
        buf(nout+1 : nout+blocks(b)%nout, :) = blocks(b)%buf(1:blocks(b)%nout, :)
        nout = nout + blocks(b)%nout
    end do
    deallocate(blocks)

    ! Re-dedup the flat stream. Shared edges curve identically whichever
    ! triangle produced them, so this collapses back to an indexed mesh.
    allocate(indexpoints(nout))
    call clipRepetitions(buf(1:nout,:), clipped, indexpoints)

    deallocate(self%points)
    allocate(self%points(size(clipped, dim=1), DIM))
    self%points = clipped
    deallocate(clipped)
    self%no_of_nodes = size(self%points, dim=1)

    ntri_new = nout / 3
    deallocate(self%elements)
    allocate(self%elements(ntri_new))
    self%no_of_elements = ntri_new
    do i = 1, ntri_new
        do k = 1, 3
            self%elements(i)%vertex(k) = indexpoints(3*(i-1) + k)
        end do
        self%elements(i)%normal = normalized(cross( &
            self%points(self%elements(i)%vertex(2), :) - self%points(self%elements(i)%vertex(1), :), &
            self%points(self%elements(i)%vertex(3), :) - self%points(self%elements(i)%vertex(1), :)))
    end do

end subroutine upsample_grid

! ---------------------------------------------------------------------------
! subdivide
!
! Splits triangle (Pa,Pb,Pc) until every edge is at most max_edge_length or
! the depth runs out, appending each leaf triangle to buf.
! ---------------------------------------------------------------------------
recursive subroutine subdivide(Pa, Na, Pb, Nb, Pc, Nc, max_edge_length, depth, &
                               adaptive, buf, nout)
    ! =========================
    ! Arguments
    ! =========================
    real(wp), intent(in)                 :: Pa(DIM), Na(DIM)
    real(wp), intent(in)                 :: Pb(DIM), Nb(DIM)
    real(wp), intent(in)                 :: Pc(DIM), Nc(DIM)
    real(wp), intent(in)                 :: max_edge_length
    integer, intent(in)                  :: depth
    logical, intent(in)                  :: adaptive
    real(wp), allocatable, intent(inout) :: buf(:,:)
    integer, intent(inout)               :: nout
    ! =========================
    ! Local variables
    ! =========================
    real(wp) :: la, lb, lc
    real(wp) :: Pab(DIM), Nab(DIM), Pbc(DIM), Nbc(DIM), Pca(DIM), Nca(DIM)
    real(wp), allocatable :: tmp(:,:)
    logical :: sa, sb, sc
    integer :: nsplit
    ! sqrt(dot_product(...)), not norm2: the intrinsic may rescale internally
    ! against overflow, which differs at the ULP level between compilers and
    ! is enough to change split decisions and the element count.

    la = sqrt(dot_product(Pb - Pc, Pb - Pc))
    lb = sqrt(dot_product(Pc - Pa, Pc - Pa))
    lc = sqrt(dot_product(Pa - Pb, Pa - Pb))

    if (depth <= 0 .or. max(la, max(lb, lc)) <= max_edge_length) then
        if (nout + 3 > size(buf, dim=1)) then
            allocate(tmp(2*size(buf, dim=1), DIM))
            tmp(1:nout, :) = buf(1:nout, :)
            call move_alloc(tmp, buf)
        end if
        buf(nout+1, :) = Pa
        buf(nout+2, :) = Pb
        buf(nout+3, :) = Pc
        nout = nout + 3
        return
    end if

    if (adaptive) then
        ! Split exactly the edges that exceed the threshold, a per-EDGE
        ! decision (never "the longest edge of this triangle", which the
        ! two triangles sharing an edge could answer differently, opening
        ! cracks). At least one holds here, or the guard above returned.
        sa = la > max_edge_length   ! BC
        sb = lb > max_edge_length   ! CA
        sc = lc > max_edge_length   ! AB
        nsplit = count([sa, sb, sc])

        if (nsplit == 1) then
            ! rotate so the long edge sits at AB (rotation keeps winding)
            if (sc) then
                call split_one(Pa, Na, Pb, Nb, Pc, Nc, max_edge_length, depth-1, buf, nout)
            else if (sa) then
                call split_one(Pb, Nb, Pc, Nc, Pa, Na, max_edge_length, depth-1, buf, nout)
            else
                call split_one(Pc, Nc, Pa, Na, Pb, Nb, max_edge_length, depth-1, buf, nout)
            end if
            return
        end if
        if (nsplit == 2) then
            ! rotate so the whole (short) edge sits at CA
            if (.not. sb) then
                call split_two(Pa, Na, Pb, Nb, Pc, Nc, max_edge_length, depth-1, buf, nout)
            else if (.not. sc) then
                call split_two(Pb, Nb, Pc, Nc, Pa, Na, max_edge_length, depth-1, buf, nout)
            else
                call split_two(Pc, Nc, Pa, Na, Pb, Nb, max_edge_length, depth-1, buf, nout)
            end if
            return
        end if
        ! nsplit == 3: all edges too long, fall through to the uniform 1-to-4
    end if

    call edge_midpoint(Pa, Na, Pb, Nb, Pab, Nab)
    call edge_midpoint(Pb, Nb, Pc, Nc, Pbc, Nbc)
    call edge_midpoint(Pc, Nc, Pa, Na, Pca, Nca)

    call subdivide(Pa,  Na,  Pab, Nab, Pca, Nca, max_edge_length, depth-1, adaptive, buf, nout)
    call subdivide(Pab, Nab, Pb,  Nb,  Pbc, Nbc, max_edge_length, depth-1, adaptive, buf, nout)
    call subdivide(Pca, Nca, Pbc, Nbc, Pc,  Nc,  max_edge_length, depth-1, adaptive, buf, nout)
    call subdivide(Pab, Nab, Pbc, Nbc, Pca, Nca, max_edge_length, depth-1, adaptive, buf, nout)

end subroutine subdivide

! ---------------------------------------------------------------------------
! split_one
!
! Exactly one edge over the threshold, canonicalized by the
! caller so that edge is AB. Bisect it: (A,Mab,C) + (Mab,B,C), both
! winding-preserving (children follow the parent's perimeter order, so facet
! normals keep their orientation).
! ---------------------------------------------------------------------------
recursive subroutine split_one(Pa, Na, Pb, Nb, Pc, Nc, max_edge_length, depth, buf, nout)
    ! =========================
    ! Arguments
    ! =========================
    real(wp), intent(in)                 :: Pa(DIM), Na(DIM)
    real(wp), intent(in)                 :: Pb(DIM), Nb(DIM)
    real(wp), intent(in)                 :: Pc(DIM), Nc(DIM)
    real(wp), intent(in)                 :: max_edge_length
    integer, intent(in)                  :: depth
    real(wp), allocatable, intent(inout) :: buf(:,:)
    integer, intent(inout)               :: nout
    ! =========================
    ! Local variables
    ! =========================
    real(wp) :: Pab(DIM), Nab(DIM)

    call edge_midpoint(Pa, Na, Pb, Nb, Pab, Nab)

    call subdivide(Pa,  Na,  Pab, Nab, Pc, Nc, max_edge_length, depth, .true., buf, nout)
    call subdivide(Pab, Nab, Pb,  Nb,  Pc, Nc, max_edge_length, depth, .true., buf, nout)

end subroutine split_one

! ---------------------------------------------------------------------------
! split_quad
!
! Strip refinement of the quad P1-P2-P3-P4, whose laterals P1-P2 and P3-P4
! may be long while the other two are short. Bisect both laterals while they
! exceed the threshold, then close on the shorter diagonal.
!
! Cutting along a diagonal instead would not work: on an anisotropic strip
! the diagonal is itself long, so every level would respawn long edges.
! ---------------------------------------------------------------------------
recursive subroutine split_quad(P1, N1, P2, N2, P3, N3, P4, N4, &
                                max_edge_length, depth, buf, nout)
    ! =========================
    ! Arguments
    ! =========================
    real(wp), intent(in)                 :: P1(DIM), N1(DIM)
    real(wp), intent(in)                 :: P2(DIM), N2(DIM)
    real(wp), intent(in)                 :: P3(DIM), N3(DIM)
    real(wp), intent(in)                 :: P4(DIM), N4(DIM)
    real(wp), intent(in)                 :: max_edge_length
    integer, intent(in)                  :: depth
    real(wp), allocatable, intent(inout) :: buf(:,:)
    integer, intent(inout)               :: nout
    ! =========================
    ! Local variables
    ! =========================
    real(wp) :: l12, l34
    real(wp) :: M12(DIM), Nm12(DIM), M34(DIM), Nm34(DIM)
    real(wp) :: d13(DIM), d24(DIM)

    l12 = sqrt(dot_product(P1 - P2, P1 - P2))
    l34 = sqrt(dot_product(P3 - P4, P3 - P4))

    if (depth > 0 .and. l12 > max_edge_length .and. l34 > max_edge_length) then
        call edge_midpoint(P1, N1, P2, N2, M12, Nm12)
        call edge_midpoint(P3, N3, P4, N4, M34, Nm34)

        call split_quad(P1, N1, M12, Nm12, M34, Nm34, P4, N4, &
                        max_edge_length, depth-1, buf, nout)
        call split_quad(M12, Nm12, P2, N2, P3, N3, M34, Nm34, &
                        max_edge_length, depth-1, buf, nout)
        return
    end if

    d13 = P3 - P1
    d24 = P4 - P2
    if (dot_product(d13, d13) <= dot_product(d24, d24)) then
        call subdivide(P1, N1, P2, N2, P3, N3, max_edge_length, depth-1, .true., buf, nout)
        call subdivide(P1, N1, P3, N3, P4, N4, max_edge_length, depth-1, .true., buf, nout)
    else
        call subdivide(P2, N2, P3, N3, P4, N4, max_edge_length, depth-1, .true., buf, nout)
        call subdivide(P2, N2, P4, N4, P1, N1, max_edge_length, depth-1, .true., buf, nout)
    end if

end subroutine split_quad

! ---------------------------------------------------------------------------
! split_two
!
! Exactly two edges over the threshold, canonicalized by the caller to AB
! and BC. (Mab,B,Mbc) peels off the corner at B, and the remaining trapezoid
! goes to split_quad. Every child keeps the parent's winding.
! ---------------------------------------------------------------------------
recursive subroutine split_two(Pa, Na, Pb, Nb, Pc, Nc, max_edge_length, depth, buf, nout)
    ! =========================
    ! Arguments
    ! =========================
    real(wp), intent(in)                 :: Pa(DIM), Na(DIM)
    real(wp), intent(in)                 :: Pb(DIM), Nb(DIM)
    real(wp), intent(in)                 :: Pc(DIM), Nc(DIM)
    real(wp), intent(in)                 :: max_edge_length
    integer, intent(in)                  :: depth
    real(wp), allocatable, intent(inout) :: buf(:,:)
    integer, intent(inout)               :: nout
    ! =========================
    ! Local variables
    ! =========================
    real(wp) :: Pab(DIM), Nab(DIM), Pbc(DIM), Nbc(DIM)

    call edge_midpoint(Pa, Na, Pb, Nb, Pab, Nab)
    call edge_midpoint(Pb, Nb, Pc, Nc, Pbc, Nbc)

    call subdivide(Pab, Nab, Pb, Nb, Pbc, Nbc, max_edge_length, depth, .true., buf, nout)

    call split_quad(Pa, Na, Pab, Nab, Pbc, Nbc, Pc, Nc, &
                    max_edge_length, depth, buf, nout)

end subroutine split_two

! ---------------------------------------------------------------------------
! edge_midpoint
!
! PN-triangle cubic-Bezier edge midpoint, curved toward the tangent planes
! at both endpoints instead of cutting the corner.
!
! Symmetric under the endpoint swap, so whichever of the two triangles
! sharing the edge computes it gets the same result and the recursion never
! cracks, with no adjacency bookkeeping. Falls back to the linear midpoint
! across a crease, and clamps the displacement separately.
! ---------------------------------------------------------------------------
subroutine edge_midpoint(Pa, Na, Pb, Nb, Pm, Nm)
    ! =========================
    ! Arguments
    ! =========================
    real(wp), intent(in)  :: Pa(DIM), Na(DIM), Pb(DIM), Nb(DIM)
    real(wp), intent(out) :: Pm(DIM), Nm(DIM)
    ! =========================
    ! Local variables
    ! =========================
    real(wp) :: wab, wba
    real(wp) :: b210(DIM), b120(DIM)
    real(wp) :: lin(DIM), disp(DIM), disp_len, cap

    Nm  = normalized(Na + Nb)
    lin = (Pa + Pb) / 2.0_wp

    if (dot_product(Na, Nb) < CREASE_COS_THRESHOLD) then
        Pm = lin
        return
    end if

    wab  = dot_product(Pb - Pa, Na)
    b210 = (2.0_wp*Pa + Pb - wab*Na) / 3.0_wp
    wba  = dot_product(Pa - Pb, Nb)
    b120 = (2.0_wp*Pb + Pa - wba*Nb) / 3.0_wp

    ! grouped, not a flat chain: under the endpoint swap the two partial sums
    ! swap and a single addition is exactly commutative, so the total is
    ! bit-identical from either triangle. A flat chain drifts by a few ULPs,
    ! enough for clipRepetitions to miss the match
    Pm = ((Pa + 3.0_wp*b210) + (3.0_wp*b120 + Pb)) / 8.0_wp

    disp     = Pm - lin
    disp_len = sqrt(dot_product(disp, disp))
    cap      = MAX_DISPLACEMENT_FRACTION * sqrt(dot_product(Pb - Pa, Pb - Pa))
    if (disp_len > cap) then
        Pm = lin + disp * (cap / disp_len)
    end if

end subroutine edge_midpoint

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
! epsilon.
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

end module UpsampleModule
