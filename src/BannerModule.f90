!
!////////////////////////////////////////////////////////////////////////////////
!
!     BannerModule
!     ------------
!
!     Startup banner for the console driver: the OCTAVARIUM wordmark drawn with
!     '8' glyphs, the octree motif, plus a one-line subtitle. Purely cosmetic,
!     prints to stdout and changes no behaviour.
!
!////////////////////////////////////////////////////////////////////////////////
!
module BannerModule

    implicit none
    private
    public :: print_banner

contains

    subroutine print_banner()
        print *
        print '(a)', '  ==================================================================================== '
        print '(a)', '    888888  888888 888888 888888  88   88  888888  888888   8888  88   88  88     88   '
        print '(a)', '    88  88  88       88   88  88  88   88  88  88  88  88    88   88   88  888   888   '
        print '(a)', '    88  88  88       88   88  88  88   88  88  88  88  88    88   88   88  88 888 88   '
        print '(a)', '    88  88  88       88   888888  88   88  888888  888888    88   88   88  88  8  88   '
        print '(a)', '    88  88  88       88   88  88   88 88   88  88  88   88   88   88   88  88     88   '
        print '(a)', '    888888  888888   88   88  88     8     88  88  88   88  8888   88888   88     88   '
        print '(a)', '  ==================================================================================== '
        print '(a)', '                          Octree Adaptive Mesh Generator'
        print *
    end subroutine print_banner

end module BannerModule
