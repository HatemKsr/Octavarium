!
!////////////////////////////////////////////////////////////////////////////////
!
!     stlFileUtility
!     --------------
!
!     Reads an STL surface, ASCII or binary, into a grid_type. STL repeats every
!     shared vertex, so the raw stream goes through clipRepetitions and the
!     facet connectivity is remapped onto the deduplicated nodes.
!
!////////////////////////////////////////////////////////////////////////////////
!
module stlFileUtility

    use precision, only:               &
!   Imported Parameters:
    wp

    use constants

    use utilities, only:               &
!   Imported Procedures:
    reporterror,                       &
    freeunit,                          &
    removeblanks,                      &
    uppercase

    use GridDataClass
    use preprocess

    implicit none

    character(*), parameter, private :: MODname = 'stlFileUtility'          ! Local module label

   ! Private Declarations:
    private

    ! Local Procedures:
    private ::                &
        loadSTLfile,          &
        stl_readfile,         &
        stl_readfile_ascii,   &
        stl_readfile_binary,  &
        is_stl_binary,        &
        update_grid

    !   Procedure overloading:
    interface loadDataFile
        module procedure loadSTLfile
    end interface loadDataFile

       !   Global (i.e. public) Declarations:
    public :: loadDataFile

contains

! ---------------------------------------------------------------------------
! loadSTLfile
!
! Loads an STL file into a grid_type, deduplicating the vertices.
! ---------------------------------------------------------------------------
subroutine loadSTLfile(self, filename)
    ! =========================
    ! Arguments
    ! =========================
    type(grid_type), intent(out) :: self
    character(len=*), intent(in) :: filename
    ! =========================
    ! Local variables
    ! =========================
    ! Local variable:
    integer :: no_of_vertex
    real(wp), pointer    :: matrix_of_vertex(:,:)
    real(wp), pointer    :: matrix_of_nodes(:,:)
    integer, allocatable :: key_index(:)

    call stl_readfile(self, matrix_of_vertex, filename)

    no_of_vertex = size(matrix_of_vertex, dim=1)
    allocate(key_index(no_of_vertex))

    ! collapse duplicate vertices; key_index maps each original vertex
    ! to its index in the unique node set
    call clipRepetitions(matrix_of_vertex, matrix_of_nodes, key_index)
    deallocate(matrix_of_vertex)

    ! rebuild element connectivity against the unique node set
    call update_grid(self, matrix_of_nodes, key_index)
    deallocate(matrix_of_nodes)
    deallocate(key_index)

end subroutine loadSTLfile

! ---------------------------------------------------------------------------
! is_stl_binary
!
! Detects a binary STL. The leading "solid" keyword is not reliable, binary
! files often carry it in their header. The size is: 84 + 50*ntri exactly
! can only be binary.
! ---------------------------------------------------------------------------
function is_stl_binary(filename) result(binary)
    ! =========================
    ! Arguments
    ! =========================
    character(len=*), intent(in) :: filename
    logical                      :: binary
    ! =========================
    ! Local variables
    ! =========================
    ! Local variable:
    integer          :: unit
    integer          :: ierr
    integer(kind=8)  :: filesize
    integer(kind=4)  :: ntri

    binary = .false.

    inquire(file=filename, size=filesize)
    if (filesize < 84) return   ! too small to even hold a binary header

    unit = freeunit()
    open(unit, file=filename, form='unformatted', access='stream', &
         status='old', action='read', iostat=ierr)
    if (ierr /= 0) return

    read(unit, iostat=ierr, pos=81) ntri
    close(unit)
    if (ierr /= 0) return

    if (filesize == 84_8 + 50_8*int(ntri, 8)) binary = .true.

end function is_stl_binary

! ---------------------------------------------------------------------------
! stl_readfile
!
! Reads an STL file, dispatching to the binary or ASCII reader depending on
! the file's actual layout (see is_stl_binary).
! ---------------------------------------------------------------------------
subroutine stl_readfile(self, matrix_of_vertex, filename)
    type(grid_type), intent(out)   :: self
    real(wp), intent(out), pointer :: matrix_of_vertex(:,:)
    character(len=*), intent(in)   :: filename

    if (is_stl_binary(filename)) then
        call stl_readfile_binary(self, matrix_of_vertex, filename)
    else
        call stl_readfile_ascii(self, matrix_of_vertex, filename)
    end if

end subroutine stl_readfile

! ---------------------------------------------------------------------------
! stl_readfile_binary
!
! Reads a binary STL directly, no ASCII conversion pass: 80-byte header,
! 4-byte triangle count, then one 50-byte record per triangle holding the
! normal and three vertices as real*4, plus an attribute count this reader
! ignores. Binary STL has no quadrilateral facets.
! ---------------------------------------------------------------------------
subroutine stl_readfile_binary(self, matrix_of_vertex, filename)
    ! =========================
    ! Arguments
    ! =========================
    type(grid_type), intent(out)   :: self
    real(wp), intent(out), pointer :: matrix_of_vertex(:,:)
    character(len=*), intent(in)   :: filename
    ! =========================
    ! Local variables
    ! =========================
    ! Local variable:
    integer         :: unit
    integer         :: i
    integer         :: k
    integer         :: ivertex
    integer         :: ierr
    integer(kind=4) :: no_of_triangles
    integer(kind=2) :: attrib
    real(kind=4)    :: normal4(DIM)
    real(kind=4)    :: vertex4(DIM, no_of_triangle_vertex)
    character(len=80) :: header

    unit = freeunit()
    open(unit, file=filename, form='unformatted', access='stream', &
         status='old', action='read', iostat=ierr)
    if (ierr /= 0) then
        call reporterror(MODname//': stl_readfile_binary reports: &
                        &cannot open STL file "'//trim(filename)//'".')
    end if

    read(unit) header
    read(unit) no_of_triangles

    self%no_of_elements = int(no_of_triangles)
    allocate(self%elements(self%no_of_elements))
    allocate(matrix_of_vertex(no_of_triangle_vertex*self%no_of_elements, DIM))

    write(*,'(a,i0)') "  STL triangles: ", self%no_of_elements

    ivertex = 0
    do i = 1, self%no_of_elements
        read(unit) normal4
        read(unit) vertex4
        read(unit) attrib

        self%elements(i)%normal(:) = real(normal4, wp)
        do k = 1, no_of_triangle_vertex
            ivertex = ivertex + 1
            matrix_of_vertex(ivertex,:) = real(vertex4(:,k), wp)
            self%elements(i)%vertex(k) = ivertex
        end do
    end do

    close(unit)

end subroutine stl_readfile_binary

! ---------------------------------------------------------------------------
! stl_readfile_ascii
!
! Reads an ASCII STL file.
! ---------------------------------------------------------------------------
subroutine stl_readfile_ascii(self, matrix_of_vertex, filename)
    ! =========================
    ! Arguments
    ! =========================
    type(grid_type), intent(out)   :: self
    real(wp), intent(out), pointer :: matrix_of_vertex(:,:)
    character(len=*), intent(in)   :: filename
    ! =========================
    ! Local variables
    ! =========================
    ! Local variable:
    integer :: unit
    integer :: i
    integer :: i1
    integer :: k
    integer :: no_of_comentlines
    integer :: no_of_triangles
    integer :: no_of_quadrilaterals
    integer :: no_of_vertex
    integer :: no_of_elements
    integer :: ivertex
    integer :: ierr
    logical :: end_of_file
    character(LENGTH) :: line
    character(LENGTH) :: processedline

    unit = freeunit()
    open(unit, file=filename, status='old', action='read', iostat=ierr)
    if (ierr /= 0) then
        call reporterror(MODname//': stl_readfile_ascii reports: &
                        &cannot open STL file "'//trim(filename)//'".')
    end if

    no_of_comentlines = 0
    do
        read(unit,'(a)', iostat=ierr) line
        if (ierr /= 0) then
            call reporterror(MODname//': stl_readfile_ascii reports: &
                            &no "facet" keyword found in "'//trim(filename)//'". &
                            &Is it an ASCII STL file?')
        end if
        processedline = adjustl(line)
        if (index(processedline, "facet") == 1) then
            backspace(unit)
            exit
        end if
        no_of_comentlines = no_of_comentlines + 1
    end do

    no_of_triangles = 0
    no_of_quadrilaterals = 0
    end_of_file = .false.
    do
        ! read "facet normal" and "outer loop"
        do i=1,2
            read(unit,'(a)') line
            if (index(line, "endsolid") > 0) then
                end_of_file = .true.
                exit
            end if
        end do
        if (end_of_file) exit

        ! read "vertex"
        no_of_vertex = 0
        do
            read(unit,'(a)') line
            processedline = adjustl(line)
            if (index(processedline, "vertex") /= 1) then
                backspace(unit)
                exit
            end if
            no_of_vertex =  no_of_vertex + 1
        end do

        select case(no_of_vertex)
        case (3)
            no_of_triangles = no_of_triangles + 1
        case (4)
            no_of_quadrilaterals = no_of_quadrilaterals + 1
        end select

        ! read "endloop" and "endfacet"
        do i=1,2
            read(unit,'(a)') line
        end do

    end do

    no_of_elements = no_of_triangles + no_of_quadrilaterals

    write(*,'(a,i0)') "  STL triangles: ", no_of_elements

    rewind(unit)

    no_of_vertex = no_of_triangle_vertex*no_of_triangles +        &
                  no_of_quadrilateral_vertex*no_of_quadrilaterals

    allocate(matrix_of_vertex(no_of_vertex, DIM))

    self%no_of_elements = no_of_elements
    allocate(self%elements(no_of_elements))

    do i=1,no_of_comentlines
        read(unit,*)
    end do

    select case (no_of_quadrilaterals)
    case (0)

        ivertex = 0
        do i=1,no_of_elements

            ! Load normal vector
            read(unit,'(a)') line
            i1 = index(line,"normal")
            read(line(i1+6:),*) self%elements(i)%normal(:)

            ! read outer loop
            read(unit,'(a)') line

            ! Load vertex
            do k=1,3
                read(unit,'(a)') line
                i1 = index(line,"vertex")
                ivertex = ivertex + 1
                read(line(i1+6:),*) matrix_of_vertex(ivertex,:)
                self%elements(i)%vertex(k) = ivertex
            end do

            ! read "endloop" and "endfacet"
            do k=1,2
                read(unit,*)
            end do

        end do

    case default

        ! reading would silently produce a garbage mesh, so stop here
        call reporterror(MODname//': stl_readfile_ascii reports: &
                        &quadrilateral facets are not supported.')

    end select

    close(unit)

end subroutine stl_readfile_ascii

! ---------------------------------------------------------------------------
! update_grid
!
! Remaps element vertex indices onto the unique node numbering produced by
! clipRepetitions.
! ---------------------------------------------------------------------------
subroutine update_grid(self, matrix_of_nodes, key_index)
    ! =========================
    ! Arguments
    ! =========================
    type(grid_type), intent(inout) :: self
    real(wp), intent(in)           :: matrix_of_nodes(:,:)
    integer, intent(in)            :: key_index(:)
    ! =========================
    ! Local variables
    ! =========================
    ! Local variable:
    integer :: i
    integer :: k
    integer :: ipoint
    integer :: jpoint

    self%no_of_nodes = size(matrix_of_nodes, dim=1)

    allocate(self%points(self%no_of_nodes, DIM))
    self%points = matrix_of_nodes

    do i=1,self%no_of_elements

        do k=1,size(self%elements(i)%vertex)
            ipoint = self%elements(i)%vertex(k)
            jpoint = key_index(ipoint)
            self%elements(i)%vertex(k) = jpoint
        end do

    end do

end subroutine update_grid

end module stlFileUtility