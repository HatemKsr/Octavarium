!
!////////////////////////////////////////////////////////////////////////////////
!
!     write_hdf5
!     ----------
!
!     Minimal HDF5 writing layer: open or create a file, write one whole
!     dataset, write one attribute. Serial and single shot, one call per
!     object, no hyperslabs and no collective I/O.
!
!     Dataset and attribute names come from the caller and belong to the HOPR
!     format, they are not internal names. Every HDF5 call is checked: a
!     silent failure here yields a truncated mesh that only breaks much
!     later, inside the solver.
!
!////////////////////////////////////////////////////////////////////////////////
!
module write_hdf5

    use HDF5

    use precision, only: &
    ! Imported Parameters:
    wp

    use utilities, only: &
    ! Imported Procedures:
    reporterror,        &
    freeunit

    implicit none

    private

    ! Public Declarations:
    public :: File_ID
    public :: OpenHDF5File, CloseHDF5File
    public :: WriteArrayToHDF5, WriteAttribute
    public :: freeunit          ! re-exported: OcTreeMeshIO reaches it through here

    character(*), parameter :: MODname = 'write_hdf5'

    ! Handle of the file currently open; callers pass it back as Loc_ID.
    integer(HID_T) :: File_ID = 0

contains

! Stops the run when an HDF5 call returned an error.
    subroutine must_succeed(ierr, what)
        integer, intent(in)          :: ierr
        character(len=*), intent(in) :: what

        if (ierr < 0) then
            call reporterror(MODname//': '//what//' failed.')
        end if

    end subroutine must_succeed

! ---------------------------------------------------------------------------
! string_type
!
! Fixed-length Fortran string datatype. The caller closes it.
! ---------------------------------------------------------------------------
    subroutine string_type(strlen, dtype)
        integer, intent(in)         :: strlen
        integer(HID_T), intent(out) :: dtype
        integer :: ierr

        call H5Tcopy_f(H5T_FORTRAN_S1, dtype, ierr)
        call must_succeed(ierr, 'H5Tcopy')
        call H5Tset_size_f(dtype, int(strlen, SIZE_T), ierr)
        call must_succeed(ierr, 'H5Tset_size')

    end subroutine string_type

! ---------------------------------------------------------------------------
! OpenHDF5File
!
! Opens the mesh file and keeps its handle in the module.
!
!   create = .true.   create it, truncating any existing one
!   create = .false.  open an existing one read-only
! ---------------------------------------------------------------------------
    subroutine OpenHDF5File(FileString, create)
        character(len=*), intent(in) :: FileString
        logical, intent(in)          :: create
        integer(HID_T) :: access_plist
        integer        :: ierr

        call H5open_f(ierr)
        call must_succeed(ierr, 'H5open')

        call H5Pcreate_f(H5P_FILE_ACCESS_F, access_plist, ierr)
        call must_succeed(ierr, 'H5Pcreate(file access)')

        if (create) then
            call H5Fcreate_f(trim(FileString), H5F_ACC_TRUNC_F, File_ID, ierr, &
                             access_prp=access_plist)
            call must_succeed(ierr, 'H5Fcreate("'//trim(FileString)//'")')
        else
            call H5Fopen_f(trim(FileString), H5F_ACC_RDONLY_F, File_ID, ierr, &
                           access_prp=access_plist)
            call must_succeed(ierr, 'H5Fopen("'//trim(FileString)//'")')
        end if

        call H5Pclose_f(access_plist, ierr)
        call must_succeed(ierr, 'H5Pclose(file access)')

    end subroutine OpenHDF5File

! Closes the file currently open.
    subroutine CloseHDF5File()
        integer :: ierr

        call H5Fclose_f(File_ID, ierr)
        call must_succeed(ierr, 'H5Fclose')
        File_ID = 0

        call H5close_f(ierr)
        call must_succeed(ierr, 'H5close')

    end subroutine CloseHDF5File

! ---------------------------------------------------------------------------
! WriteArrayToHDF5
!
! Writes one whole array as a new dataset under Loc_ID. Exactly one of
! RealArray, IntegerArray or StrArray must be present. nVal(1:Rank) gives
! the shape; the buffer is declared by element count since the data arrives
! flat.
! ---------------------------------------------------------------------------
    subroutine WriteArrayToHDF5(Loc_ID, ArrayName, Rank, nVal, &
                                RealArray, IntegerArray, StrArray)
        ! =========================
        ! Arguments
        ! =========================
        integer(HID_T), intent(in)   :: Loc_ID
        character(len=*), intent(in) :: ArrayName
        integer, intent(in)          :: Rank
        integer, intent(in)          :: nVal(Rank)
        real(wp),           intent(in), optional :: RealArray(product(nVal))
        integer,            intent(in), optional :: IntegerArray(product(nVal))
        character(len=255), intent(in), optional :: StrArray(product(nVal))
        ! =========================
        ! Local variables
        ! =========================
        integer(HID_T)   :: dspace, dset, dtype
        integer(HSIZE_T) :: dims(Rank)
        integer          :: ierr
        logical          :: is_string

        dims      = int(nVal, HSIZE_T)
        is_string = present(StrArray)

        if (is_string) then
            call string_type(len(StrArray(1)), dtype)
        else if (present(RealArray)) then
            dtype = H5T_NATIVE_DOUBLE
        else if (present(IntegerArray)) then
            dtype = H5T_NATIVE_INTEGER
        else
            call reporterror(MODname//': WriteArrayToHDF5 reports: &
                             &no data argument given for "'//trim(ArrayName)//'".')
            return
        end if

        call H5Screate_simple_f(Rank, dims, dspace, ierr)
        call must_succeed(ierr, 'H5Screate_simple("'//trim(ArrayName)//'")')

        call H5Dcreate_f(Loc_ID, trim(ArrayName), dtype, dspace, dset, ierr)
        call must_succeed(ierr, 'H5Dcreate("'//trim(ArrayName)//'")')

        if (present(RealArray)) then
            call H5Dwrite_f(dset, dtype, RealArray, dims, ierr)
        else if (present(IntegerArray)) then
            call H5Dwrite_f(dset, dtype, IntegerArray, dims, ierr)
        else
            call H5Dwrite_f(dset, dtype, StrArray, dims, ierr)
        end if
        call must_succeed(ierr, 'H5Dwrite("'//trim(ArrayName)//'")')

        call H5Dclose_f(dset, ierr)
        call must_succeed(ierr, 'H5Dclose("'//trim(ArrayName)//'")')
        call H5Sclose_f(dspace, ierr)
        call must_succeed(ierr, 'H5Sclose("'//trim(ArrayName)//'")')
        if (is_string) then
            call H5Tclose_f(dtype, ierr)
            call must_succeed(ierr, 'H5Tclose("'//trim(ArrayName)//'")')
        end if

    end subroutine WriteArrayToHDF5

! ---------------------------------------------------------------------------
! WriteAttribute
!
! Attaches one attribute of nVal elements to Loc_ID_in, or to the named
! dataset when DataSetName is given. Exactly one of the value arguments must
! be present. A logical is stored as 0/1, the HOPR convention. H5Awrite_f is
! used through its C_PTR form, which is the interface HDF5 exposes for a
! caller-typed buffer.
! ---------------------------------------------------------------------------
    subroutine WriteAttribute(Loc_ID_in, AttribName, nVal, DataSetName, &
                              RealScalar, IntScalar, StrScalar, LogicalScalar, &
                              RealArray, IntArray, StrArray)

        use, intrinsic :: ISO_C_BINDING, only: C_PTR, C_LOC
        ! =========================
        ! Arguments
        ! =========================
        integer(HID_T), intent(in)   :: Loc_ID_in
        character(len=*), intent(in) :: AttribName
        integer, intent(in)          :: nVal
        character(len=*), intent(in), optional         :: DataSetName
        real(wp),         intent(in), optional, target :: RealScalar
        integer,          intent(in), optional, target :: IntScalar
        character(len=*), intent(in), optional, target :: StrScalar(1)
        logical,          intent(in), optional         :: LogicalScalar
        real(wp),         intent(in), optional, target :: RealArray(nVal)
        integer,          intent(in), optional, target :: IntArray(nVal)
        character(len=*), intent(in), optional, target :: StrArray(nVal)
        ! =========================
        ! Local variables
        ! =========================
        integer(HID_T)   :: loc, dspace, attr, dtype
        integer(HSIZE_T) :: dims(1)
        integer, target  :: logical_as_int
        type(C_PTR)      :: buf
        integer          :: ierr
        logical          :: is_string, opened_dataset
        ! Attach to a named dataset if asked, otherwise to Loc_ID_in itself.

        opened_dataset = .false.
        loc = Loc_ID_in
        if (present(DataSetName)) then
            if (len_trim(DataSetName) > 0) then
                call H5Dopen_f(File_ID, trim(DataSetName), loc, ierr)
                call must_succeed(ierr, 'H5Dopen("'//trim(DataSetName)//'")')
                opened_dataset = .true.
            end if
        end if

        dims(1)   = int(nVal, HSIZE_T)
        is_string = present(StrScalar) .or. present(StrArray)

        if (present(StrScalar)) then
            call string_type(len(StrScalar(1)), dtype)
            buf = C_LOC(StrScalar(1))
        else if (present(StrArray)) then
            call string_type(len(StrArray(1)), dtype)
            buf = C_LOC(StrArray(1))
        else if (present(RealScalar)) then
            dtype = H5T_NATIVE_DOUBLE
            buf   = C_LOC(RealScalar)
        else if (present(RealArray)) then
            dtype = H5T_NATIVE_DOUBLE
            buf   = C_LOC(RealArray)
        else if (present(IntScalar)) then
            dtype = H5T_NATIVE_INTEGER
            buf   = C_LOC(IntScalar)
        else if (present(IntArray)) then
            dtype = H5T_NATIVE_INTEGER
            buf   = C_LOC(IntArray)
        else if (present(LogicalScalar)) then
            logical_as_int = merge(1, 0, LogicalScalar)
            dtype          = H5T_NATIVE_INTEGER
            buf            = C_LOC(logical_as_int)
        else
            call reporterror(MODname//': WriteAttribute reports: &
                             &no value argument given for "'//trim(AttribName)//'".')
            return
        end if

        call H5Screate_simple_f(1, dims, dspace, ierr)
        call must_succeed(ierr, 'H5Screate_simple("'//trim(AttribName)//'")')

        call H5Acreate_f(loc, trim(AttribName), dtype, dspace, attr, ierr)
        call must_succeed(ierr, 'H5Acreate("'//trim(AttribName)//'")')

        call H5Awrite_f(attr, dtype, buf, ierr)
        call must_succeed(ierr, 'H5Awrite("'//trim(AttribName)//'")')

        call H5Aclose_f(attr, ierr)
        call must_succeed(ierr, 'H5Aclose("'//trim(AttribName)//'")')
        call H5Sclose_f(dspace, ierr)
        call must_succeed(ierr, 'H5Sclose("'//trim(AttribName)//'")')
        if (is_string) then
            call H5Tclose_f(dtype, ierr)
            call must_succeed(ierr, 'H5Tclose("'//trim(AttribName)//'")')
        end if
        if (opened_dataset) then
            call H5Dclose_f(loc, ierr)
            call must_succeed(ierr, 'H5Dclose("'//trim(DataSetName)//'")')
        end if

    end subroutine WriteAttribute

end module write_hdf5
