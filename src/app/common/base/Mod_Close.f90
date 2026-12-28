!> The close of a file hydra writes itself, with the check that the file on disk holds what was written to it.
!
!  gfortran (12) keeps the small writes of a unit in its buffer and loses the error of the write that empties it (a
!  full disk, a quota, a file-size limit): the WRITE, the FLUSH and the CLOSE give iostat 0 and the file is cut. The
!  size the unit reports just before its close counts what was written, its buffer included; the file's size after
!  the close counts what reached the disk. Large unformatted items give their error at the write.
!  Not seen by this check, and not met by hydra's files (unformatted, stream, opened anew with status 'replace'): a
!  formatted record longer than half gfortran's buffer (4096 characters), which a full disk takes with iostat 0,
!  after which the unit takes nothing more and reports less than the file holds or as much; a file opened without
!  truncation over a longer one, whose unit starts at the old size.
module hydra_Mod_Close
  use iso_fortran_env, only: int64
  implicit none
  private
  public :: Close_Written, CLOSE_CUT

  !> The status of a close whose file on disk does not hold what its unit held
  integer, parameter :: CLOSE_CUT = 5100

contains

  !> Closes unit u, open for writing on file path. Its status: the CLOSE's iostat when not 0; CLOSE_CUT when the file
  !  after the close does not hold what the unit held just before it (a file that is gone too); otherwise 0. A unit
  !  that cannot tell its size is closed unchecked.
  integer function Close_Written ( u, path ) result(status)
    integer,          intent(in) :: u
    character(len=*), intent(in) :: path
    integer(int64) :: before, after
    integer :: ios

    before = -1_int64
    inquire( unit=u, size=before, iostat=ios )
    if ( ios /= 0 ) before = -1_int64
    close( u, iostat=status )
    if ( status /= 0 .or. before < 0_int64 ) return
    after = -1_int64
    inquire( file=path, size=after, iostat=ios )
    if ( ios /= 0 ) after = -1_int64
#ifdef __GFORTRAN__
    ! gfortran counts its buffer in the unit's size: a file of another size lost data
    if ( after /= before ) status = CLOSE_CUT
#else
    ! another run-time library may leave its buffer out of the unit's size, and gives the errors of its writes
    if ( after < before ) status = CLOSE_CUT
#endif

  end function Close_Written

end module hydra_Mod_Close
