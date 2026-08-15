!
!////////////////////////////////////////////////////////////////////////////////
!
!     ResumeFileUtility
!     -----------------
!
!     The run's resume file (resume_file.dat): a small text log opened at
!     startup and closed at the end. The module owns the unit number so callers
!     only ask for it via get_resumefile.
!
!////////////////////////////////////////////////////////////////////////////////
!
module ResumeFileUtility

    use utilities, only:               &
!   Imported Procedures:
    freeunit

    implicit none

    integer, save, private :: unit

contains

! ---------------------------------------------------------------------------
! open_resumefile
!
! Opens resume_file.dat and writes its header.
! ---------------------------------------------------------------------------
function open_resumefile() result(ierr)
    integer :: ierr

    unit = freeunit()

    open(unit=unit, file='resume_file.dat', status='unknown', action='write', iostat=ierr)

    ! Header goes to the resume file only; stdout gets the console banner
    ! (see BannerModule) instead.
    write(unit,*)
    write(unit,'(a)') "------------------------------------------"
    write(unit,'(a)') "     Quadtree application tool            "
    write(unit,'(a)') "------------------------------------------"
    write(unit,*)

end function open_resumefile

! ---------------------------------------------------------------------------
! get_resumefile
!
! Returns the unit number of the open resume file.
! ---------------------------------------------------------------------------
function get_resumefile() result(iunit)
    integer :: iunit

    iunit = unit

end function get_resumefile


! ---------------------------------------------------------------------------
! close_resumefile
!
! Writes the closing line and closes the resume file.
! ---------------------------------------------------------------------------
function close_resumefile() result(ierr)
    integer :: ierr
    ! Resume file only; stdout already got the "Done." line from main.

    write(unit,*)
    write(unit,'(a)') "The program has finished successfully!"
    write(unit,*)

    close(unit=unit, iostat=ierr)

end function close_resumefile

end module ResumeFileUtility
