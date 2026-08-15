!
!////////////////////////////////////////////////////////////////////////////////
!
!     OcTreeMeshIO
!     ------------
!
!     Output for the octree mesh library: write_vtk produces a legacy VTK
!     file, writeforest_HDF5 the HDF5 mesh in the HOPR layout.
!
!////////////////////////////////////////////////////////////////////////////////
!
module OcTreeMeshIO

    use precision, only: &
    ! Imported Parameters:
    wp

    use OcTreeTypes
    use write_hdf5

    implicit none

    private
    public :: write_vtk, writeforest_HDF5

contains

! Legacy VTK preamble, four fixed lines.
    subroutine write_vtk_header(unit)
        integer, intent(in) :: unit

        write(unit,'(a)') "# vtk DataFile Version 3.0"
        write(unit,'(a)') "vtk output"
        write(unit,'(a)') "ASCII"
        write(unit,'(a)') "DATASET UNSTRUCTURED_GRID"

    end subroutine write_vtk_header

! ---------------------------------------------------------------------------
! write_vtk
!
! Writes every leaf of the forest to a legacy VTK unstructured grid.
! ---------------------------------------------------------------------------
    subroutine write_vtk(my_forest, binary)
        ! =========================
        ! Arguments
        ! =========================
        type(forest), pointer :: my_forest
        logical, intent(in)   :: binary
        ! =========================
        ! Local variables
        ! =========================
        real(wp), allocatable  :: Mat(:,:)
        real(wp), allocatable  :: Mat_P(:,:)
        integer*4, allocatable :: Mat_e(:,:)
        integer*4              :: Mat_z(9)
        type(dynamicquadtreenode), pointer :: elem
        integer                :: unit
        integer, allocatable   :: indexpoints(:)
        integer*4              :: i, j, n, k, numpoints
        integer                :: idx
        integer                :: c
        character(64)          :: header

        n = 0
        do i = 1, my_forest%numberoftrees
            n = n + my_forest%tree(i)%numberofleaves
        end do
        i = 1
        allocate(Mat(8*n, 3))
        allocate(indexpoints(8*n))

        ! Reuse Corner_Node_ID, the exact integer identity set by get_coordID,
        ! rather than an epsilon dedup: the VTK point count then matches the
        ! HDF5 node count. Corner order i..i+7 already follows the
        ! child_offset_* convention.
        allocate(Mat_P(my_forest%Number_Nodes, 3))

        do j = 1, my_forest%numberoftrees
            do idx = 1, my_forest%tree(j)%numberofleaves
                elem => my_forest%tree(j)%leaves(idx)%p
                Mat(i,1)   = elem%Xq(1)
                Mat(i,2)   = elem%Yq(1)
                Mat(i,3)   = elem%Zq(1)
                Mat(i+1,1) = elem%Xq(2)
                Mat(i+1,2) = elem%Yq(1)
                Mat(i+1,3) = elem%Zq(1)
                Mat(i+2,1) = elem%Xq(2)
                Mat(i+2,2) = elem%Yq(2)
                Mat(i+2,3) = elem%Zq(1)
                Mat(i+3,1) = elem%Xq(1)
                Mat(i+3,2) = elem%Yq(2)
                Mat(i+3,3) = elem%Zq(1)
                Mat(i+4,1) = elem%Xq(1)
                Mat(i+4,2) = elem%Yq(1)
                Mat(i+4,3) = elem%Zq(2)
                Mat(i+5,1) = elem%Xq(2)
                Mat(i+5,2) = elem%Yq(1)
                Mat(i+5,3) = elem%Zq(2)
                Mat(i+6,1) = elem%Xq(2)
                Mat(i+6,2) = elem%Yq(2)
                Mat(i+6,3) = elem%Zq(2)
                Mat(i+7,1) = elem%Xq(1)
                Mat(i+7,2) = elem%Yq(2)
                Mat(i+7,3) = elem%Zq(2)
                do c = 1, 8
                    indexpoints(i+c-1) = elem%Corner_Node_ID(c)
                    Mat_P(elem%Corner_Node_ID(c), :) = Mat(i+c-1, :)
                end do
                i = i + 8
            end do
        end do

        allocate(Mat_e(n, 9))
        Mat_e    = 0
        numpoints = my_forest%Number_Nodes

        i = 1
        k = 1
        do while (i <= 8*n)
            Mat_z(1) = 8
            Mat_z(2) = indexpoints(i)   - 1
            Mat_z(3) = indexpoints(i+1) - 1
            Mat_z(4) = indexpoints(i+2) - 1
            Mat_z(5) = indexpoints(i+3) - 1
            Mat_z(6) = indexpoints(i+4) - 1
            Mat_z(7) = indexpoints(i+5) - 1
            Mat_z(8) = indexpoints(i+6) - 1
            Mat_z(9) = indexpoints(i+7) - 1
            Mat_e(k,:) = Mat_z
            k = k + 1
            i = i + 8
        end do

        write(*,'(a)', advance='no') '  Writing VTK file...'

        if (binary) then
            ! Legacy VTK binary: header lines are ASCII on the same stream,
            ! data blocks are big-endian (CONVERT='big_endian' byte-swaps
            ! every numeric write), with one blank line after each block.
            unit = freeunit()
            open(unit, file="forest.vtk", access='stream', form='unformatted', &
                 convert='big_endian', status='replace')

            write(unit) "# vtk DataFile Version 3.0"//achar(10)
            write(unit) "vtk output"//achar(10)
            write(unit) "BINARY"//achar(10)
            write(unit) "DATASET UNSTRUCTURED_GRID"//achar(10)

            write(header,'(a,i0,a)') "POINTS ", numpoints, " double"
            write(unit) trim(header)//achar(10)
            do i = 1, numpoints
                write(unit) Mat_P(i,1), Mat_P(i,2), Mat_P(i,3)
            end do
            write(unit) achar(10)

            write(header,'(a,i0,a,i0)') "CELLS ", n, " ", n*9
            write(unit) trim(header)//achar(10)
            do i = 1, n
                write(unit) Mat_e(i,:)
            end do
            write(unit) achar(10)

            write(header,'(a,i0)') "CELL_TYPES ", n
            write(unit) trim(header)//achar(10)
            do i = 1, n
                write(unit) int(12,4)
            end do
            write(unit) achar(10)
        else
            ! 'replace', like the binary branch: reopening an existing file
            ! as 'old' does not truncate it, so a run producing a shorter
            ! mesh than the last one left the previous run's tail behind.
            unit = freeunit()
            open(unit, file="forest.vtk", status="replace", action="write")

            call write_vtk_header(unit)
            write(unit,'(a,i10,a)') 'POINTS ', numpoints, ' double'
            do i = 1, numpoints
                write(unit,'(10E20.10)') Mat_p(i,:)
            end do
            write(unit,'(a,2i10)') 'CELLS ', n, n*8 + n
            do i = 1, n
                write(unit,'(10i10)') Mat_e(i,:)
            end do
            write(unit,'(a,i10)') 'CELL_TYPES ', n
            do i = 1, n
                write(unit,'(i2)') 12
            end do
        end if

        write(*,'(a)') '   done'

        close(unit)
        deallocate(Mat_e)
        deallocate(Mat)
        deallocate(Mat_P)
        deallocate(indexpoints)
    end subroutine write_vtk

! ---------------------------------------------------------------------------
! HOPR2HORSESSideMap2
!
! Side permutation from the HOPR numbering to the HORSES one.
! ---------------------------------------------------------------------------
    pure function HOPR2HORSESSideMap2() result(HSideMap2)
        implicit none
        integer :: HSideMap2(6)

        HSideMap2(1) = 3
        HSideMap2(2) = 1
        HSideMap2(3) = 4
        HSideMap2(4) = 2
        HSideMap2(5) = 6
        HSideMap2(6) = 5
    end function HOPR2HORSESSideMap2

! ---------------------------------------------------------------------------
! writeforest_HDF5
!
! Writes the forest connectivity and geometry to an HDF5 mesh in the HOPR
! layout. scale multiplies the coordinates on their way into NodeCoords,
! 1.0 being the STL's own size. Every other dataset is scale independent.
! ---------------------------------------------------------------------------
    subroutine writeforest_HDF5(my_forest, FileString, scale)
        ! =========================
        ! Arguments
        ! =========================
        type(forest), pointer           :: my_forest
        CHARACTER(LEN=*), INTENT(IN)    :: FileString
        real(wp), INTENT(IN)            :: scale
        ! =========================
        ! Local variables
        ! =========================
        integer :: n, i, j, k, l, m
        type(dynamicquadtreenode), pointer :: elem
        integer :: idx
        integer :: off_Side, off_node, locnSides, locnNodes
        integer, allocatable :: sides(:,:,:)
        integer, allocatable :: SideInfo(:,:)
        integer, allocatable :: sidemap(:)
        integer :: newid
        integer, allocatable :: ElemInfo(:,:)
        real(wp), allocatable :: NodeCoords(:,:)
        integer, allocatable :: GlobalNodeIDs(:)
        CHARACTER(LEN=255) :: BCNames(6)
        real(wp), allocatable :: Mat(:,:)
        integer :: Number_BoundaryFaces, Number_InteriorFaces, Number_MasterFaces, Number_SlaveFaces, Number_SlaveRows
        integer :: interm

        n = 0
        do i = 1, my_forest%numberoftrees
            n = n + my_forest%tree(i)%numberofleaves
        end do

        ! ---- SideInfo -------------------------------------------------------
        allocate(sides(6*my_forest%Number_Elements, 6, 2))
        allocate(SideInfo(5, my_forest%Number_Faces_HDF5))
        SideInfo = 0
        i = 1
        do j = 1, my_forest%numberoftrees
            do idx = 1, my_forest%tree(j)%numberofleaves
                elem => my_forest%tree(j)%leaves(idx)%p
                do k = 1, 6
                    sides(i,   k, :) = elem%face(1, k, :)
                    sides(i+1, k, :) = elem%face(2, k, :)
                    sides(i+2, k, :) = elem%face(3, k, :)
                    sides(i+3, k, :) = elem%face(4, k, :)
                    sides(i+4, k, :) = elem%face(5, k, :)
                    sides(i+5, k, :) = elem%face(6, k, :)
                end do
                i = i + 6
            end do
        end do

        j = 1
        i = 1
        do while (j <= my_forest%Number_Faces_HDF5)
            SideInfo(1,j) = 4
            SideInfo(2,j) = sides(i,1,1)
            ! face(i,2,1) tags the face: 1..6 = boundary (BC index), negative
            ! = interior. Boundary faces have no neighbour, so col 3 stays 0.
            if (sides(i,2,1) >= 1 .and. sides(i,2,1) <= 6) then
                SideInfo(3,j) = 0
                SideInfo(5,j) = sides(i,2,1)
            end if
            if (sides(i,2,1) == -2) then   ! conforming interior face
                SideInfo(3,j) = sides(i,3,1)
                ! col 4 = 10*nbLocSide + flip (HOPR orientation code). On an
                ! axis-aligned octree only two flips occur, selected by the
                ! neighbour's local side number.
                SideInfo(4,j) = 10*sides(i,3,2)
                select case(sides(i,3,2))
                    case(6,5,3,1)
                        SideInfo(4,j) = SideInfo(4,j) + 1
                    case(4,2)
                        SideInfo(4,j) = SideInfo(4,j) + 2
                end select
            end if
            if (sides(i,2,1) == -3) then ! big mortar master side
                SideInfo(3,j) = -1
                SideInfo(4,j) =  0
                do k = 1, 4
                    SideInfo(1, j+k) = 104
                    SideInfo(2, j+k) = sides(((sides(i,2+k,1)-1)*6+1) + (sides(i,2+k,2)-1), 1, 1)
                    SideInfo(3, j+k) = sides(i, 2+k, 1)
                end do
                j = j + 4
            end if
            if (sides(i,2,1) == -4) then ! small mortar slave side
                SideInfo(1,j) = -104
                SideInfo(2,j) = -sides(i,1,1)
                SideInfo(3,j) =  sides(i,3,1)
                ! flip alone on a slave row, without the 10*nbLocSide term the
                ! branch above carries: col 3 already names the master and the
                ! mortar group gives its local side
                SideInfo(4,j) = 0
                select case(sides(i,3,2))
                    case(6,5,3,1)
                        SideInfo(4,j) = 1
                    case(4,2)
                        SideInfo(4,j) = 2
                end select
            end if
            j = j + 1
            i = i + 1
        end do

        ! by order of first occurrence: a reader rebuilding faces with a
        ! sequential counter must find |ID| equal to that counter
        allocate(sidemap(my_forest%Number_Faces))
        sidemap = 0
        newid = 0
        do i = 1, my_forest%Number_Faces_HDF5
            k = abs(SideInfo(2,i))
            if (k == 0) cycle
            if (sidemap(k) == 0) then
                newid = newid + 1
                sidemap(k) = newid
            end if
            SideInfo(2,i) = sign(sidemap(k), SideInfo(2,i))
        end do
        deallocate(sidemap)

        Number_BoundaryFaces   = 0
        Number_InteriorFaces = 0
        Number_MasterFaces  = 0
        Number_SlaveFaces   = 0
        Number_SlaveRows      = 0
        do i = 1, my_forest%Number_Faces_HDF5
            if (SideInfo(5,i) /= 0) Number_BoundaryFaces = Number_BoundaryFaces + 1
            if ((SideInfo(3,i) > 0) .and. (SideInfo(2,i) > 0) &
                .and. (SideInfo(4,i) > 0)) Number_InteriorFaces = Number_InteriorFaces + 1
            if (SideInfo(3,i) < 0) then
                Number_MasterFaces = Number_MasterFaces + 1
                Number_SlaveFaces  = Number_SlaveFaces  + 4
            end if
            if (SideInfo(1,i) < 0) Number_SlaveRows = Number_SlaveRows + 1
        end do
        ! so the summary stays correct after a checkpoint reload, where
        ! get_faces_connection is skipped
        my_forest%Number_MasterFaces = Number_MasterFaces
        my_forest%Number_SlaveFaces  = Number_SlaveFaces

        deallocate(sides)

        ! ---- ElemInfo -------------------------------------------------------
        allocate(ElemInfo(6, my_forest%Number_Elements))

        off_Side  = 0
        off_node  = 0
        locnNodes = 0
        locnSides = 0
        i = 1
        do j = 1, my_forest%numberoftrees
            do idx = 1, my_forest%tree(j)%numberofleaves
                elem => my_forest%tree(j)%leaves(idx)%p
                locnSides = locnSides + 6
                locnNodes = locnNodes + 8
                m = 0
                do l = 1, 6
                    if (elem%Mortar_Type(l) == 1) m = m + 1
                end do
                locnSides    = locnSides + 4*m
                ElemInfo(1,i) = 108
                ElemInfo(2,i) = 1
                ElemInfo(3,i) = off_Side
                ElemInfo(4,i) = locnSides
                ElemInfo(5,i) = off_node
                ElemInfo(6,i) = locnNodes
                off_Side = locnSides
                off_node = locnNodes
                i = i + 1
            end do
        end do

        ! ---- Node coordinates -----------------------------------------------
        allocate(Mat(8*my_forest%Number_Elements, 3))

        ! ---- GlobalNodeIDs --------------------------------------------------
        allocate(GlobalNodeIDs(8*my_forest%Number_Elements))
        i = 0
        do j = 1, my_forest%numberoftrees
            do idx = 1, my_forest%tree(j)%numberofleaves
                elem => my_forest%tree(j)%leaves(idx)%p
                GlobalNodeIDs(1+i) = elem%Corner_Node_ID(1)
                GlobalNodeIDs(2+i) = elem%Corner_Node_ID(2)
                GlobalNodeIDs(3+i) = elem%Corner_Node_ID(3)
                GlobalNodeIDs(4+i) = elem%Corner_Node_ID(4)
                GlobalNodeIDs(5+i) = elem%Corner_Node_ID(5)
                GlobalNodeIDs(6+i) = elem%Corner_Node_ID(6)
                GlobalNodeIDs(7+i) = elem%Corner_Node_ID(7)
                GlobalNodeIDs(8+i) = elem%Corner_Node_ID(8)
                i = i + 8
            end do
        end do
        do i = 1, my_forest%Number_Elements
            interm = GlobalNodeIDs((i-1)*8 + 4)
            GlobalNodeIDs((i-1)*8 + 4) = GlobalNodeIDs((i-1)*8 + 3)
            GlobalNodeIDs((i-1)*8 + 3) = interm
            interm = GlobalNodeIDs((i-1)*8 + 8)
            GlobalNodeIDs((i-1)*8 + 8) = GlobalNodeIDs((i-1)*8 + 7)
            GlobalNodeIDs((i-1)*8 + 7) = interm
        end do

        ! Scaled, in HOPR tensor order: corners 3/4 and 7/8 swapped relative
        ! to the library order, matching the swap applied to GlobalNodeIDs.
        i = 1
        do j = 1, my_forest%numberoftrees
            do idx = 1, my_forest%tree(j)%numberofleaves
                elem => my_forest%tree(j)%leaves(idx)%p
                Mat(i,   1) = elem%Xq(1)*scale
                Mat(i,   2) = elem%Yq(1)*scale
                Mat(i,   3) = elem%Zq(1)*scale
                Mat(i+1, 1) = elem%Xq(2)*scale
                Mat(i+1, 2) = elem%Yq(1)*scale
                Mat(i+1, 3) = elem%Zq(1)*scale
                Mat(i+2, 1) = elem%Xq(1)*scale
                Mat(i+2, 2) = elem%Yq(2)*scale
                Mat(i+2, 3) = elem%Zq(1)*scale
                Mat(i+3, 1) = elem%Xq(2)*scale
                Mat(i+3, 2) = elem%Yq(2)*scale
                Mat(i+3, 3) = elem%Zq(1)*scale
                Mat(i+4, 1) = elem%Xq(1)*scale
                Mat(i+4, 2) = elem%Yq(1)*scale
                Mat(i+4, 3) = elem%Zq(2)*scale
                Mat(i+5, 1) = elem%Xq(2)*scale
                Mat(i+5, 2) = elem%Yq(1)*scale
                Mat(i+5, 3) = elem%Zq(2)*scale
                Mat(i+6, 1) = elem%Xq(1)*scale
                Mat(i+6, 2) = elem%Yq(2)*scale
                Mat(i+6, 3) = elem%Zq(2)*scale
                Mat(i+7, 1) = elem%Xq(2)*scale
                Mat(i+7, 2) = elem%Yq(2)*scale
                Mat(i+7, 3) = elem%Zq(2)*scale
                i = i + 8
            end do
        end do
        allocate(NodeCoords(3, 8*my_forest%Number_Elements))
        NodeCoords = transpose(Mat(:,:))
        deallocate(Mat)

        n = my_forest%Number_Nodes

        BCNames(1) = 'left'
        BCNames(2) = 'right'
        BCNames(3) = 'front'
        BCNames(4) = 'back'
        BCNames(5) = 'bottom'
        BCNames(6) = 'top'

        call OpenHDF5File(FileString, create=.TRUE.)

        call WriteAttribute(File_ID, 'Version',      1, RealScalar=1.0d0)
        call WriteAttribute(File_ID, 'Ngeo',         1, IntScalar=1)
        call WriteAttribute(File_ID, 'nElems',       1, IntScalar=my_forest%Number_Elements)
        call WriteAttribute(File_ID, 'nSides',       1, IntScalar=my_forest%Number_Faces_HDF5)
        call WriteAttribute(File_ID, 'nNodes',       1, IntScalar=8*my_forest%Number_Elements)
        call WriteAttribute(File_ID, 'nUniqueSides', 1, IntScalar=my_forest%Number_Faces)
        call WriteAttribute(File_ID, 'nUniqueNodes', 1, IntScalar=n)
        call WriteAttribute(File_ID, 'nBCs',         1, IntScalar=6)

        call WriteArrayToHDF5(File_ID, 'BCNames',      1, (/6/),                  StrArray=BCNames)
        call WriteArrayToHDF5(File_ID, 'ElemInfo',     2, (/6, my_forest%Number_Elements/), IntegerArray=ElemInfo)
        call WriteArrayToHDF5(File_ID, 'SideInfo',     2, (/5, my_forest%Number_Faces_HDF5/), IntegerArray=SideInfo)
        call WriteArrayToHDF5(File_ID, 'NodeCoords',   2, (/3, 8*my_forest%Number_Elements/), RealArray=NodeCoords)
        call WriteArrayToHDF5(File_ID, 'GlobalNodeIDs',1, (/8*my_forest%Number_Elements/),  IntegerArray=GlobalNodeIDs)
        call CloseHDF5File()

        deallocate(SideInfo)
        deallocate(ElemInfo)
        deallocate(NodeCoords)
        deallocate(GlobalNodeIDs)
    end subroutine writeforest_HDF5

end module OcTreeMeshIO
