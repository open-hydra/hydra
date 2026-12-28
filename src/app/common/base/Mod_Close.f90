!> The close of a file hydra writes itself, with the check that the file on disk holds what was written to it.
!
!  gfortran (12.2, 12.3) keeps the small writes of a unit in its buffer and loses the error of the write that empties
!  it (a full disk, a quota, a file-size limit): the WRITE, the FLUSH and the CLOSE give iostat 0 and the file is cut.
!  The size the unit reports just before its close counts what was written, the file's size after the close what
!  reached the disk: they differ when the file is cut. ifx reports the error at the write.
!  Not caught: a formatted file whose first record gfortran writes past its buffer (5000 characters; 100 are caught) on
!  a disk with no byte free: the unit then reports the size 0, as the file has. It can report less than the file holds
!  (0 for 2500 bytes on disk), so any difference counts, not only a shorter file.
module hydra_Mod_Close
  use iso_fortran_env, only: int64
  implicit none
  private
  public :: Close_Written, CLOSE_CUT

  !> The status of a close whose file is cut (or missing) on disk
  integer, parameter :: CLOSE_CUT = 5100

contains

  !> Closes unit u, open for writing on file path. Its status: the CLOSE's iostat when not 0; CLOSE_CUT when the file's
  !  size after the close is not the unit's just before it (a file that is gone too); otherwise 0.
  integer function Close_Written ( u, path ) result(status)
    integer,          intent(in) :: u
    character(len=*), intent(in) :: path
    integer(int64) :: before, after
    integer :: ios

    before = -1_int64
    inquire( unit=u, size=before, iostat=ios )
    if ( ios /= 0 ) before = -1_int64
    close( u, iostat=status )
    if ( status /= 0 ) return
    ! a unit that cannot tell its size (-1) is not checked
    if ( before < 0_int64 ) return
    after = -1_int64
    inquire( file=path, size=after, iostat=ios )
    if ( ios /= 0 ) after = -1_int64
    if ( after /= before ) status = CLOSE_CUT

  end function Close_Written

end module hydra_Mod_Close
