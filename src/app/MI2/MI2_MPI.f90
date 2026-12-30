!> hydra-MI2 on several MPI ranks: the start and the end of MPI, the stops, the sums over the blocks and the mesh a
!  solver's set-up takes. MOSE's partition (MOSE_Mod_MPI block_owner) is the partition of the three solvers.
!
!  A sum over the blocks goes from the owner of one block to the owner of the next (Chain_Take, Chain_Pass) and the
!  owner of the last block gives it to every rank (Chain_End): each rank count adds the same numbers in the same order
!  as one rank does, so the books do not depend on the number of ranks. A minimum, a maximum and a count are exact on
!  any number of ranks (Global_Min, Global_Max, Global_Sum_I, Global_Any). On one rank every routine but the stops does
!  nothing, and the stops end the run as error stop 1 did.
module hydraMI2_MPI
#ifdef USE_MPI
  use mpi_f08
#endif
  use iso_fortran_env, only: R8 => real64, int64, output_unit, error_unit
  use MOSE_Mod_MPI,    only: mpi_rank_, mpi_size_, mpi_is_root, block_owner, is_local_block

  implicit none
  private

  public :: mpi_rank_, mpi_size_, mpi_is_root, block_owner, is_local_block
  public :: MI2_MPI_Init, MI2_MPI_Finalize, MI2_Stop_All, MI2_Abort
  public :: Global_Min, Global_Max, Global_Sum_I, Global_Any
  public :: Chain_Take, Chain_Pass, Chain_End
  public :: Root_Gather, Mesh_Carrier, Check_Owners, File_Digest, Same_File_All, Bcast_Text, Same_Reason
  public :: Read_Text, Same_Text_All

  !> The tags of hydra's messages, apart from MOSE's (0-11) and ICE's
  integer, parameter :: TAG_CHAIN = 9101, TAG_GATHER = 9102

  interface Chain_Take
    module procedure Chain_Take_1, Chain_Take_N
  end interface Chain_Take
  interface Chain_Pass
    module procedure Chain_Pass_1, Chain_Pass_N
  end interface Chain_Pass
  interface Chain_End
    module procedure Chain_End_1, Chain_End_N
  end interface Chain_End

contains

  !> MPI for the three solvers: MOSE's mpi_init_env starts it (MPI_THREAD_FUNNELED: the calls come from the primary
  !  thread outside the parallel regions), ICE's (no communicator: MPI_COMM_WORLD) and IGLOO's take its ranks; IGLOO's
  !  before any mpi_bcast_orion (Mesh_Carrier). A rank other than 0 writes its standard output
  !  to MI2-rank<r>.log in the case folder: the log of the run is rank 0's, which names those files.
  subroutine MI2_MPI_Init ()
    use MOSE_Mod_MPI,  only: MOSE_mpi_init => mpi_init_env
    use ICE_Mod_MPI,   only: ICE_mpi_init => mpi_init_env
    use IGLOO_Mod_MPI, only: IGLOO_mpi_init => mpi_init_env
    implicit none
    character(len=32) :: f

    call MOSE_mpi_init()
    call ICE_mpi_init()
    call IGLOO_mpi_init()
    if ( .not. mpi_is_root ) then
      write(f,'(A,I0,A)') 'MI2-rank', mpi_rank_, '.log'
      open( unit=output_unit, file=trim(f), status='replace', action='write' )
    elseif ( mpi_size_ == 2 ) then
      write(*,'(A)') ' [MI2] the output of MPI rank 1, its errors included, goes to MI2-rank1.log in the folder of the run'
    elseif ( mpi_size_ > 2 ) then
      write(*,'(A,I0,A,I0,A)') ' [MI2] the output of MPI ranks 1 to ', mpi_size_ - 1, ', their errors included, goes to '// &
        'MI2-rank1.log to MI2-rank', mpi_size_ - 1, '.log in the folder of the run'
    endif

  end subroutine MI2_MPI_Init


  !> The end of MPI: MOSE's and ICE's persistent requests freed, then hydra's MPI_FINALIZE after a barrier. hydra calls
  !  no solver's mpi_finalize_env (only the solvers' own programs do).
  subroutine MI2_MPI_Finalize ()
#ifdef USE_MPI
    use MOSE_Mod_GhostExchange, only: MOSE_cleanup_ghost => cleanup_ghost_schedule
    use ICE_Mod_GhostExchange,  only: ICE_cleanup_ghost => cleanup_ghost_schedule
#endif
    implicit none
#ifdef USE_MPI
    integer :: ierr
#endif

    flush( output_unit )
#ifdef USE_MPI
    call MOSE_cleanup_ghost()
    call ICE_cleanup_ghost()
    call MPI_BARRIER( MPI_COMM_WORLD, ierr )
    call MPI_FINALIZE( ierr )
#endif

  end subroutine MI2_MPI_Finalize


  !> The stop on an error that every rank finds on the same data (input files every rank reads, values every rank holds
  !  or has received): the ranks wait for each other, so that what rank 0 wrote is out, then end together with exit code
  !  1. Every rank must reach it; on one rank, and without MPI, it is error stop 1. It writes nothing itself.
  subroutine MI2_Stop_All ()
    implicit none
#ifdef USE_MPI
    integer :: ierr
#endif

    flush( output_unit )
#ifdef USE_MPI
    call MPI_BARRIER( MPI_COMM_WORLD, ierr )
    call MPI_FINALIZE( ierr )
#endif
    error stop 1

  end subroutine MI2_Stop_All


  !> The stop on an error that one rank finds on its own blocks: MPI_ABORT ends every rank (a file rank 0 cannot write
  !  is a warning, not a stop). A rank other than 0 says on standard error where its message is. On one rank, and without
  !  MPI, error stop 1 (after MPI_FINALIZE in an MPI build).
  subroutine MI2_Abort ()
    implicit none
#ifdef USE_MPI
    integer :: ierr
#endif

    flush( output_unit )
#ifdef USE_MPI
    if ( mpi_size_ > 1 ) then
      if ( .not. mpi_is_root ) write(error_unit,'(A,I0,A,I0,A)') ' [MI2] rank ', mpi_rank_, &
        ' stopped on an error: see MI2-rank', mpi_rank_, '.log'
      flush( error_unit )
      call MPI_ABORT( MPI_COMM_WORLD, 1, ierr )
    endif
    ! one rank: MPI ends as at a stop of every rank
    call MPI_FINALIZE( ierr )
#endif
    error stop 1

  end subroutine MI2_Abort


  !> x, the least over the ranks
  subroutine Global_Min ( x )
    implicit none
    real(R8), intent(inout) :: x
#ifdef USE_MPI
    real(R8) :: y
    integer  :: ierr

    if ( mpi_size_ <= 1 ) return
    call MPI_ALLREDUCE( x, y, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, ierr )
    x = y
#endif

  end subroutine Global_Min


  !> x, the largest over the ranks
  subroutine Global_Max ( x )
    implicit none
    real(R8), intent(inout) :: x
#ifdef USE_MPI
    real(R8) :: y
    integer  :: ierr

    if ( mpi_size_ <= 1 ) return
    call MPI_ALLREDUCE( x, y, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr )
    x = y
#endif

  end subroutine Global_Max


  !> n, summed over the ranks
  subroutine Global_Sum_I ( n )
    implicit none
    integer, intent(inout) :: n
#ifdef USE_MPI
    integer :: m, ierr

    if ( mpi_size_ <= 1 ) return
    call MPI_ALLREDUCE( n, m, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr )
    n = m
#endif

  end subroutine Global_Sum_I


  !> l, true on every rank when it is true on one
  subroutine Global_Any ( l )
    implicit none
    logical, intent(inout) :: l
#ifdef USE_MPI
    logical :: m
    integer :: ierr

    if ( mpi_size_ <= 1 ) return
    call MPI_ALLREDUCE( l, m, 1, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr )
    l = m
#endif

  end subroutine Global_Any


  !> Before the cells of block b, which this rank owns, are added to carry: the carry the owner of block b-1 passed,
  !  when that owner is another rank (Chain_Pass)
  subroutine Chain_Take_N ( b, carry )
    implicit none
    integer,  intent(in)    :: b
    real(R8), intent(inout) :: carry(:)
#ifdef USE_MPI
    integer :: ierr

    if ( mpi_size_ <= 1 ) return
    if ( b <= 1 ) return
    if ( block_owner(b-1) == mpi_rank_ ) return
    call MPI_RECV( carry, size(carry), MPI_DOUBLE_PRECISION, block_owner(b-1), TAG_CHAIN, MPI_COMM_WORLD, &
                   MPI_STATUS_IGNORE, ierr )
#endif

  end subroutine Chain_Take_N


  !> After the cells of block b, which this rank owns: carry to the owner of block b+1, when that owner is another rank
  subroutine Chain_Pass_N ( b, carry )
    implicit none
    integer,  intent(in) :: b
    real(R8), intent(in) :: carry(:)
#ifdef USE_MPI
    integer :: ierr

    if ( mpi_size_ <= 1 ) return
    if ( b >= size(block_owner) ) return
    if ( block_owner(b+1) == mpi_rank_ ) return
    call MPI_SEND( carry, size(carry), MPI_DOUBLE_PRECISION, block_owner(b+1), TAG_CHAIN, MPI_COMM_WORLD, ierr )
#endif

  end subroutine Chain_Pass_N


  !> After the loop over the blocks: the carry of the owner of the last block, on every rank
  subroutine Chain_End_N ( carry )
    implicit none
    real(R8), intent(inout) :: carry(:)
#ifdef USE_MPI
    integer :: ierr

    if ( mpi_size_ <= 1 ) return
    call MPI_BCAST( carry, size(carry), MPI_DOUBLE_PRECISION, block_owner(size(block_owner)), MPI_COMM_WORLD, ierr )
#endif

  end subroutine Chain_End_N


  subroutine Chain_Take_1 ( b, carry )
    implicit none
    integer,  intent(in)    :: b
    real(R8), intent(inout) :: carry
    real(R8) :: c(1)

    if ( mpi_size_ <= 1 ) return
    c(1) = carry
    call Chain_Take_N( b, c )
    carry = c(1)

  end subroutine Chain_Take_1


  subroutine Chain_Pass_1 ( b, carry )
    implicit none
    integer,  intent(in) :: b
    real(R8), intent(in) :: carry

    if ( mpi_size_ <= 1 ) return
    call Chain_Pass_N( b, [carry] )

  end subroutine Chain_Pass_1


  subroutine Chain_End_1 ( carry )
    implicit none
    real(R8), intent(inout) :: carry
    real(R8) :: c(1)

    if ( mpi_size_ <= 1 ) return
    c(1) = carry
    call Chain_End_N( c )
    carry = c(1)

  end subroutine Chain_End_1


  !> The n values a(1:n) of block b, from the rank that owns it to rank 0 (rank 0's own blocks stay where they are).
  !  Every rank calls it for the same b, in increasing order of b.
  subroutine Root_Gather ( b, a, n )
    implicit none
    integer,  intent(in)    :: b, n
    real(R8), intent(inout) :: a(*)
#ifdef USE_MPI
    integer :: ierr

    if ( mpi_size_ <= 1 ) return
    if ( block_owner(b) == 0 ) return
    if ( mpi_rank_ == block_owner(b) ) then
      call MPI_SEND( a, n, MPI_DOUBLE_PRECISION, 0, TAG_GATHER, MPI_COMM_WORLD, ierr )
    elseif ( mpi_is_root ) then
      call MPI_RECV( a, n, MPI_DOUBLE_PRECISION, block_owner(b), TAG_GATHER, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr )
    endif
#endif

  end subroutine Root_Gather


  !> MOSE's blocks for a solver's set-up, on every rank: names, dimensions and the mesh of every block from rank 0 (after
  !  MOSE's set-up the other ranks hold no mesh: MOSE IO_Solution Setup_Output_Solution), the format options and the
  !  strand from this rank's field (each rank has them); no variables. On one rank, MOSE's field without its variables.
  subroutine Mesh_Carrier ( MOSE_IOfield, carrier )
    use Lib_ORION_data, only: orion_data, copyORION
    use IGLOO_Mod_MPI,  only: mpi_bcast_orion
    implicit none
    type(orion_data), intent(in)  :: MOSE_IOfield
    type(orion_data), intent(out) :: carrier
    integer :: b

    if ( mpi_is_root ) then
      call copyORION( MOSE_IOfield, carrier )
      do b = 1, size(carrier%block)
        if ( allocated(carrier%block(b)%vars) ) deallocate( carrier%block(b)%vars )
      enddo
    endif
    call mpi_bcast_orion( carrier )
    carrier%strandid = MOSE_IOfield%strandid
    carrier%tec      = MOSE_IOfield%tec
    carrier%vtk      = MOSE_IOfield%vtk
    carrier%p3d      = MOSE_IOfield%p3d

  end subroutine Mesh_Carrier


  !> Another solver's partition of the blocks against MOSE's, the one hydra hands every solver: a block they put on
  !  different ranks stops the run (every rank holds both maps). who: ICE; IGLOO, the blocks it owns on this rank (a
  !  rank whose blocks differ ends every rank: it alone sees it).
  subroutine Check_Owners ( who )
    use ICE_Mod_MPI,   only: ICE_owner => block_owner
    use IGLOO_Mod_MPI, only: IGLOO_owns => owns_block
    implicit none
    character(len=*), intent(in) :: who
    integer :: b

    if ( mpi_size_ <= 1 ) return
    if ( who == 'IGLOO' ) then
      ! an offer or a removal posted on a block IGLOO does not own here would be refused, the run going on
      do b = 1, size(block_owner)
        if ( IGLOO_owns(b) .eqv. is_local_block(b) ) cycle
        write(*,'(A,I0,A,I0,A)') ' [ERROR] MI2: IGLOO and MOSE disagree on block ', b, ' and rank ', mpi_rank_, &
          ': the solvers must share one partition of the blocks'
        call MI2_Abort()
      enddo
      return
    endif
    if ( who /= 'ICE' ) return
    if ( .not. allocated(ICE_owner) ) then
      write(*,'(A)') ' [ERROR] MI2: ICE has no partition of the blocks after its set-up'
      call MI2_Stop_All()
    endif
    if ( size(ICE_owner) /= size(block_owner) ) then
      write(*,'(A,I0,A,I0,A)') ' [ERROR] MI2: ICE has ', size(ICE_owner), ' blocks and MOSE ', size(block_owner), &
        ': the two solvers must read one mesh'
      call MI2_Stop_All()
    endif
    do b = 1, size(block_owner)
      if ( ICE_owner(b) == block_owner(b) ) cycle
      write(*,'(A,I0,A,I0,A,I0,A)') ' [ERROR] MI2: ICE puts block ', b, ' on rank ', ICE_owner(b), ', MOSE on rank ', &
        block_owner(b), ': the solvers must share one partition of the blocks'
      call MI2_Stop_All()
    enddo

  end subroutine Check_Owners


  !> A digest of the bytes of file path (Text_Digest of them). On one rank it reads nothing and returns -1 (Same_File_All
  !  then does nothing either); -1 also when the file cannot be read.
  function File_Digest ( path ) result( h )
    implicit none
    character(len=*), intent(in) :: path
    integer(int64) :: h(3)
    character(len=:), allocatable :: s

    h = -1_int64
    if ( mpi_size_ <= 1 ) return
    call Read_Text( path, s, h )

  end function File_Digest


  !> The bytes of file path in text, and their digest h (Text_Digest); on any number of ranks. A file that cannot be
  !  read: text empty, h = -1.
  subroutine Read_Text ( path, text, h )
    implicit none
    character(len=*),              intent(in)  :: path
    character(len=:), allocatable, intent(out) :: text
    integer(int64),                intent(out) :: h(3)
    integer(int64) :: n
    integer :: u, err

    text = ''
    h = -1_int64
    open( newunit=u, file=path, access='stream', form='unformatted', action='read', status='old', iostat=err )
    if ( err /= 0 ) return
    inquire( unit=u, size=n )
    if ( n < 0 ) then
      close( u )
      return
    endif
    deallocate( text )
    allocate( character(len=n) :: text )
    err = 0
    if ( n > 0 ) read( u, iostat=err ) text
    close( u )
    if ( err /= 0 ) then
      text = ''
      return
    endif
    h = Text_Digest( text )

  end subroutine Read_Text


  !> A digest of the bytes of s: its length and two sums modulo 2^31 - 1 (no overflow in 64 bits).
  pure function Text_Digest ( s ) result( h )
    implicit none
    character(len=*), intent(in) :: s
    integer(int64) :: h(3)
    integer(int64), parameter :: P = 2147483647_int64
    integer(int64) :: a, b
    integer :: i

    a = 1_int64
    b = 0_int64
    do i = 1, len(s)
      a = mod( a + int(iachar(s(i:i)), int64), P )
      b = mod( b + a, P )
    enddo
    h = [int(len(s), int64), a, b]

  end function Text_Digest


  !> text, on every rank, that of rank from: its length, then its characters. Nothing on one rank.
  subroutine Bcast_Text ( text, from )
    implicit none
    character(len=:), allocatable, intent(inout) :: text
    integer,                       intent(in)    :: from
#ifdef USE_MPI
    integer :: n, ierr

    if ( mpi_size_ <= 1 ) return
    n = 0
    if ( mpi_rank_ == from .and. allocated(text) ) n = len(text)
    call MPI_BCAST( n, 1, MPI_INTEGER, from, MPI_COMM_WORLD, ierr )
    if ( mpi_rank_ /= from ) then
      if ( allocated(text) ) deallocate( text )
      allocate( character(len=n) :: text )
    endif
    if ( n > 0 ) call MPI_BCAST( text, n, MPI_CHARACTER, from, MPI_COMM_WORLD, ierr )
#endif

  end subroutine Bcast_Text


  !> One reason on every rank: why is empty on every rank when it is on each, else it is the reason of the lowest rank
  !  that has one, with that rank's number when another rank has none. Every rank calls it; nothing on one rank.
  subroutine Same_Reason ( why )
    implicit none
    character(len=:), allocatable, intent(inout) :: why
#ifdef USE_MPI
    character(len=48) :: at
    integer :: first, n, ierr

    if ( mpi_size_ <= 1 ) return
    if ( .not. allocated(why) ) why = ''
    first = merge( mpi_rank_, mpi_size_, len(why) > 0 )
    call MPI_ALLREDUCE( MPI_IN_PLACE, first, 1, MPI_INTEGER, MPI_MIN, MPI_COMM_WORLD, ierr )
    if ( first == mpi_size_ ) return
    n = merge( 1, 0, len(why) > 0 )
    call MPI_ALLREDUCE( MPI_IN_PLACE, n, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr )
    call Bcast_Text( why, first )
    if ( n < mpi_size_ ) then
      write(at,'(A,I0,A)') ' (on MPI rank ', first, '; another rank had none)'
      why = why//trim(at)
    endif
#endif

  end subroutine Same_Reason


  !> Every rank read the same bytes of path: the digest each rank took before it read the file (before), and the one of
  !  the file now, must be the same on every rank and equal to each other; otherwise every rank stops (an error every
  !  rank finds: MI2_Stop_All). absent: a file no rank can read passes too (the caller's read then says so on every
  !  rank). Every rank calls it, after its read and before any check of what it read; nothing on one rank.
  subroutine Same_File_All ( path, before, absent )
    implicit none
    character(len=*),  intent(in) :: path
    integer(int64),    intent(in) :: before(3)
    logical, optional, intent(in) :: absent
#ifdef USE_MPI
    integer(int64) :: h(6), lo(6), hi(6)
    integer :: ierr
    logical :: none

    if ( mpi_size_ <= 1 ) return
    h(1:3) = before
    h(4:6) = File_Digest( path )
    call MPI_ALLREDUCE( h, lo, 6, MPI_INTEGER8, MPI_MIN, MPI_COMM_WORLD, ierr )
    call MPI_ALLREDUCE( h, hi, 6, MPI_INTEGER8, MPI_MAX, MPI_COMM_WORLD, ierr )
    none = .false.
    if ( present(absent) ) none = absent
    if ( all(lo == hi) .and. all(lo(1:3) == lo(4:6)) .and. (lo(1) >= 0_int64 .or. none) ) return
    call Not_Same( path )
#endif

  end subroutine Same_File_All


  !> Every rank read the same text of path: the digests of what each rank read (Read_Text), h, are the same on every
  !  rank; otherwise every rank stops (MI2_Stop_All). absent: a file no rank could read passes too. Every rank calls it,
  !  between its reading of the text and the parsing of that text; nothing on one rank.
  subroutine Same_Text_All ( path, h, absent )
    implicit none
    character(len=*),  intent(in) :: path
    integer(int64),    intent(in) :: h(3)
    logical, optional, intent(in) :: absent
#ifdef USE_MPI
    integer(int64) :: lo(3), hi(3)
    integer :: ierr
    logical :: none

    if ( mpi_size_ <= 1 ) return
    call MPI_ALLREDUCE( h, lo, 3, MPI_INTEGER8, MPI_MIN, MPI_COMM_WORLD, ierr )
    call MPI_ALLREDUCE( h, hi, 3, MPI_INTEGER8, MPI_MAX, MPI_COMM_WORLD, ierr )
    none = .false.
    if ( present(absent) ) none = absent
    if ( all(lo == hi) .and. (lo(1) >= 0_int64 .or. none) ) return
    call Not_Same( path )
#endif

  end subroutine Same_Text_All


  !> The ranks did not read one path: every rank says so and stops.
  subroutine Not_Same ( path )
    implicit none
    character(len=*), intent(in) :: path

    write(*,'(3A)') ' [ERROR] MI2: the MPI ranks did not all read the same ', path, ' (it differs between the '// &
      'ranks, or it changed while they read it): every rank must read one file'
    call MI2_Stop_All()

  end subroutine Not_Same

end module hydraMI2_MPI
