!
!////////////////////////////////////////////////////////////////////////////////
!
!     MeshCheckpoint
!     --------------
!
!     Saves and reloads the finished forest, after get_coordID, to a binary
!     file, so a later run skips the STL load and the whole octree build and
!     goes straight to output. Build once, reuse across many invocations.
!
!     Only what the writers and the summary need is persisted: per leaf Xq,
!     Yq, Zq, Corner_Node_ID, face, Mortar_Type and level, plus the forest
!     scalars. The pointer-linked octree is not, since it only serves during
!     construction and balancing. Reloaded leaves are therefore standalone
!     allocations, which is why Delete_forest frees them separately.
!
!     The file opens with a magic string and a format version, so an outdated
!     checkpoint is named as such instead of surfacing as a bogus corruption
!     error.
!
!////////////////////////////////////////////////////////////////////////////////
!
module MeshCheckpoint

    use precision, only: &
    ! Imported Parameters:
    wp

    use utilities, only: &
    ! Imported Procedures:
    reporterror,        &
    freeunit

    use OcTreeTypes

    implicit none

    private

    character(*), parameter :: MODname = 'MeshCheckpoint'

    ! File format tag and version. Bump CHK_VERSION on ANY change to what
    ! save_forest_checkpoint writes; old files are then rejected by name
    ! instead of failing as a corrupt read.
    character(*), parameter :: CHK_MAGIC   = 'OCTAVCHK'
    integer,      parameter :: CHK_VERSION = 1

    public :: save_forest_checkpoint
    public :: load_forest_checkpoint

contains

! Writes the finished forest to the checkpoint file.
subroutine save_forest_checkpoint(my_forest, filename)
    ! =========================
    ! Arguments
    ! =========================
    type(forest), pointer    :: my_forest
    character(*), intent(in) :: filename
    ! =========================
    ! Local variables
    ! =========================
    type(dynamicquadtreenode), pointer :: elem
    integer :: unit, ierr, i, k

    unit = freeunit()
    open(unit, file=filename, form='unformatted', access='stream', &
         status='replace', action='write', iostat=ierr)
    if (ierr /= 0) then
        call reporterror(MODname//': save_forest_checkpoint reports: &
                         &"open" did not execute correctly.')
    end if

    write(unit) CHK_MAGIC, CHK_VERSION
    write(unit) my_forest%Grid_N, my_forest%Grid_M, my_forest%Grid_O
    write(unit) my_forest%numberoftrees
    write(unit) my_forest%Number_Nodes, my_forest%Number_Faces, my_forest%Number_Faces_HDF5, my_forest%Number_Elements

    do i = 1, my_forest%numberoftrees
        write(unit) my_forest%tree(i)%numberofleaves
    end do

    do i = 1, my_forest%numberoftrees
        do k = 1, my_forest%tree(i)%numberofleaves
            elem => my_forest%tree(i)%leaves(k)%p
            write(unit) elem%Xq, elem%Yq, elem%Zq, elem%Corner_Node_ID, &
                        elem%face, elem%Mortar_Type, elem%level
        end do
    end do

    close(unit)

end subroutine save_forest_checkpoint

! Rebuilds a forest from a checkpoint file.
subroutine load_forest_checkpoint(my_forest, filename)
    ! =========================
    ! Arguments
    ! =========================
    type(forest), pointer    :: my_forest
    character(*), intent(in) :: filename
    ! =========================
    ! Local variables
    ! =========================
    integer :: unit, ierr, i, k, version
    character(len(CHK_MAGIC)) :: magic

    unit = freeunit()
    open(unit, file=filename, form='unformatted', access='stream', &
         status='old', action='read', iostat=ierr)
    if (ierr /= 0) then
        call reporterror(MODname//': load_forest_checkpoint reports: &
                         &"open" did not execute correctly (file missing?).')
    end if

    allocate(my_forest)
    my_forest%from_checkpoint = .true.
    nullify(my_forest%connectivity)

    read(unit, iostat=ierr) magic, version
    if (ierr /= 0 .or. magic /= CHK_MAGIC) then
        call reporterror(MODname//': load_forest_checkpoint reports: &
                         &not an Octavarium checkpoint (missing format tag). &
                         &Regenerate it with save_mesh = .true.')
    end if
    if (version /= CHK_VERSION) then
        call reporterror(MODname//': load_forest_checkpoint reports: &
                         &checkpoint written by a different format version. &
                         &Regenerate it with save_mesh = .true.')
    end if

    read(unit, iostat=ierr) my_forest%Grid_N, my_forest%Grid_M, my_forest%Grid_O
    if (ierr == 0) read(unit, iostat=ierr) my_forest%numberoftrees
    if (ierr == 0) read(unit, iostat=ierr) my_forest%Number_Nodes, my_forest%Number_Faces, &
                                            my_forest%Number_Faces_HDF5, my_forest%Number_Elements
    if (ierr /= 0) then
        call reporterror(MODname//': load_forest_checkpoint reports: &
                         &"read" did not execute correctly (truncated/&
                         &corrupt checkpoint file header?).')
    end if

    allocate(my_forest%tree(my_forest%numberoftrees))
    do i = 1, my_forest%numberoftrees
        my_forest%tree(i)%index_tree = i
        read(unit, iostat=ierr) my_forest%tree(i)%numberofleaves
        if (ierr /= 0) then
            call reporterror(MODname//': load_forest_checkpoint reports: &
                             &"read" did not execute correctly (truncated/&
                             &corrupt checkpoint file, tree leaf counts).')
        end if
        ! placeholder root: no children, nothing to walk. Only exists so
        ! Delete_forest's unconditional deallocate(for%tree(i)%root) has
        ! something valid to free.
        allocate(my_forest%tree(i)%root)
    end do

    do i = 1, my_forest%numberoftrees
        allocate(my_forest%tree(i)%leaves(my_forest%tree(i)%numberofleaves))
        do k = 1, my_forest%tree(i)%numberofleaves
            allocate(my_forest%tree(i)%leaves(k)%p)
            read(unit, iostat=ierr) my_forest%tree(i)%leaves(k)%p%Xq,      &
                                     my_forest%tree(i)%leaves(k)%p%Yq,      &
                                     my_forest%tree(i)%leaves(k)%p%Zq,      &
                                     my_forest%tree(i)%leaves(k)%p%Corner_Node_ID, &
                                     my_forest%tree(i)%leaves(k)%p%face,    &
                                     my_forest%tree(i)%leaves(k)%p%Mortar_Type, &
                                     my_forest%tree(i)%leaves(k)%p%level
            if (ierr /= 0) then
                call reporterror(MODname//': load_forest_checkpoint reports: &
                                 &"read" did not execute correctly (truncated/&
                                 &corrupt checkpoint file, leaf data).')
            end if
        end do
    end do

    ! Per-tree maximum level, rebuilt from the leaves just restored rather
    ! than stored alongside them: one source of truth, so the aggregate can
    ! never drift from the data it summarises.
    do i = 1, my_forest%numberoftrees
        my_forest%tree(i)%maxlevel = 0
        do k = 1, my_forest%tree(i)%numberofleaves
            my_forest%tree(i)%maxlevel = max(my_forest%tree(i)%maxlevel, &
                                             my_forest%tree(i)%leaves(k)%p%level)
        end do
    end do

    close(unit)

end subroutine load_forest_checkpoint

end module MeshCheckpoint
