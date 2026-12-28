!> The phases of a case. hydra-MI2 finds the phase files of INPUT/ (Find_Phases, before the solvers' setup) and gives the
!  gas to MOSE. ICE and IGLOO choose their phase themselves, with the key `phase` of their own sections, which hydra
!  does not read: after its setup, each says which one it runs (Take_Phase).
module hydraMI2_Mod_Import
  use hydraMI2_MPI, only: MI2_Stop_All
  use hydra_Parameters_m, only: llen_

  implicit none
  private
  public :: Find_Phases, Take_Phase, Report_Phases

  !> One entry per *phase.txt of INPUT/ found in filelist.txt.
  type :: phase_entry_t
    character(len=llen_) :: file     = ''   ! as listed, e.g. INPUT/partL-phase.txt
    character(len=llen_) :: name     = ''   ! partL   ('' for the unnamed INPUT/phase.txt)
    character(len=llen_) :: prefix   = ''   ! partL-  ('' when unnamed)
    character(len=16)    :: kind     = ''   ! 'ideal-gas' | 'condensed'
    character(len=24)    :: word     = ''   ! type word on line 1 as written by ATLAS (e.g. liquid-dispersed)
    character(len=8)     :: solver   = ''   ! 'MOSE' | 'ICE' | 'IGLOO' | '' (unused)
  end type phase_entry_t

  type(phase_entry_t), allocatable :: ph(:)

contains

  !> Read line 1 of every *phase.txt of INPUT/, check their names and give the one ideal gas to MOSE.
  subroutine Find_Phases()
    use hydra_Get_File_List_m,   only: Get_File_List
    use MOSE_Global_m,           only: MOSE_phase_prefix
    use hydraMI2_MPI,            only: Global_Any, File_Digest, Same_File_All
    use iso_fortran_env,         only: int64
    implicit none
    character(len=llen_), allocatable :: file_list(:)
    integer :: i, j, num_files, n
    integer :: iGas
    logical :: listed, missing
    integer(int64) :: h(3)

    ! filelist.txt, which figaro solve writes: without it on any rank every rank stops here (the shared reader would
    ! end the ranks with a bare stop)
    inquire( file='filelist.txt', exist=listed )
    missing = .not. listed
    call Global_Any( missing )
    if ( missing ) then
      write(*,'(A)') ' [ERROR] MI2: no filelist.txt in the case folder (figaro solve writes it: the INPUT/*phase.txt files)'
      call MI2_Stop_All ()
    endif
    h = File_Digest( 'filelist.txt' )
    call Get_File_List(file_list, num_files)
    ! every rank read the same list (else every rank stops here, naming it)
    call Same_File_All( 'filelist.txt', h )

    ! --- discover -------------------------------------------------------------------------
    allocate(ph(num_files))
    n = 0
    do i = 1, num_files
      if (index(file_list(i), 'phase.txt') == 0) cycle
      n = n + 1
      ph(n)%file = adjustl(file_list(i))
      call Split_Phase_Filename(ph(n)%file, ph(n)%name, ph(n)%prefix)
      call Read_Phase_Header(ph(n)%file, ph(n)%kind, ph(n)%word)
    enddo
    if (n == 0) then
      write(*,'(A)') '[ERROR] [MI2] no INPUT/'//'*phase.txt listed in filelist.txt'
      call MI2_Stop_All ()
    endif
    ph = ph(1:n)

    ! --- naming rules ----------------------------------------------------------------------
    if (n > 1) then
      do i = 1, n
        if (len_trim(ph(i)%name) == 0) then
          write(*,'(A)') '[ERROR] [MI2] '//trim(ph(i)%file)//' is an UNNAMED phase but the case has '// &
                         'other phase files. ATLAS matches phases by substring and the empty name '// &
                         'matches every phase: give every [GPB-Phase*] a distinct name.'
          call MI2_Stop_All ()
        endif
      enddo
      do i = 1, n
        do j = 1, n
          if (i == j) cycle
          if (trim(ph(i)%name) == trim(ph(j)%name)) then
            write(*,'(A)') '[ERROR] [MI2] two phase files share the name "'//trim(ph(i)%name)//'": '// &
                           trim(ph(i)%file)//' and '//trim(ph(j)%file)
            call MI2_Stop_All ()
          endif
          if (index(trim(ph(i)%name), trim(ph(j)%name)) > 0) then
            write(*,'(A)') '[ERROR] [MI2] phase name "'//trim(ph(j)%name)//'" is a substring of "'// &
                           trim(ph(i)%name)//'". ATLAS (BCB/ICB) associates phases by substring '// &
                           'match, so these two would cross-associate silently. Rename one.'
            call MI2_Stop_All ()
          endif
        enddo
      enddo
    endif

    ! --- gas --------------------------------------------------------------------------------
    iGas = 0
    do i = 1, n
      if (ph(i)%kind /= 'ideal-gas') cycle
      if (iGas /= 0) then
        write(*,'(A)') '[ERROR] [MI2] two ideal-gas phases: '//trim(ph(iGas)%file)//' and '// &
                       trim(ph(i)%file)//'. MOSE takes exactly one.'
        call MI2_Stop_All ()
      endif
      iGas = i
      ph(i)%solver = 'MOSE'
    enddo
    if (iGas == 0) then
      write(*,'(A)') '[ERROR] [MI2] no ideal-gas phase file found (MOSE needs one)'
      call MI2_Stop_All ()
    endif

    if (len_trim(ph(iGas)%prefix) > len(MOSE_phase_prefix)) then
      write(*,'(A,I0,A)') '[ERROR] [MI2] phase name "'//trim(ph(iGas)%name)//'" does not fit MOSE''s prefix buffer '// &
                          '(max ', len(MOSE_phase_prefix)-1, ' characters)'
      call MI2_Stop_All ()
    endif
    MOSE_phase_prefix = trim(ph(iGas)%prefix)

  end subroutine Find_Phases


  !> After the setup of solver ('ICE' or 'IGLOO'): the phase it runs, by its prefix. Stops when that is no condensed
  !  phase of INPUT/, or the one the other solver runs.
  subroutine Take_Phase(solver, prefix)
    implicit none
    character(len=*), intent(in) :: solver, prefix
    integer :: i, k

    k = 0
    do i = 1, size(ph)
      if (ph(i)%kind == 'condensed' .and. trim(ph(i)%prefix) == trim(prefix)) k = i
    enddo
    if (k == 0) then
      write(*,'(A)') '[ERROR] [MI2] '//solver//' runs the phase of INPUT/'//trim(prefix)//'phase.txt, which is not '// &
                     'among the condensed phases that filelist.txt lists'
      call MI2_Stop_All ()
    endif
    if (len_trim(ph(k)%solver) > 0) then
      write(*,'(A)') '[ERROR] [MI2] '//trim(ph(k)%solver)//' and '//solver//' both run '//trim(ph(k)%file)//'. One '// &
                     'condensed phase cannot feed both solvers (the gas would receive it twice): give each its own '// &
                     'with the key phase of its [ICE-Parameters] or [IGLOO-Parameters] section'
      call MI2_Stop_All ()
    endif
    ph(k)%solver = solver

  end subroutine Take_Phase


  !> After every solver's setup: which solver runs each phase (a group of the Coupling section, hydra_MI2).
  subroutine Report_Phases()
    use hydra_Mod_Print, only: Print_Group, Print_Item
    implicit none
    integer :: i

    call Print_Group('Phases')
    do i = 1, size(ph)
      if (len_trim(ph(i)%solver) == 0) then
        call Print_Item(trim(ph(i)%file), trim(ph(i)%word)//', unused: no solver runs it')
      else
        call Print_Item(trim(ph(i)%file), trim(ph(i)%word)//', '//trim(ph(i)%solver))
      endif
    enddo

  end subroutine Report_Phases


  !> INPUT/partL-phase.txt -> name 'partL', prefix 'partL-'; INPUT/phase.txt -> '', ''.
  subroutine Split_Phase_Filename(file, name, prefix)
    implicit none
    character(len=*), intent(in)  :: file
    character(len=*), intent(out) :: name, prefix
    character(len=llen_) :: base
    integer :: islash, ilen

    islash = scan(trim(file), '/', back=.true.)
    base   = file(islash+1:)
    ilen   = len_trim(base)

    if (trim(base) == 'phase.txt') then
      name = ''; prefix = ''
      return
    endif
    if (ilen <= 10 .or. base(ilen-9:ilen) /= '-phase.txt') then
      write(*,'(A)') '[ERROR] [MI2] cannot parse phase file name "'//trim(file)// &
                     '": expected INPUT/<name>-phase.txt or INPUT/phase.txt'
      call MI2_Stop_All ()
    endif
    name = base(1:ilen-10)
    if (index(trim(name), '-') > 0) then
      write(*,'(A)') '[ERROR] [MI2] phase name "'//trim(name)//'" contains "-": ATLAS and hydra split '// &
                     'the file name on the first dash, so the prefix would be wrong. Rename the phase.'
      call MI2_Stop_All ()
    endif
    prefix = trim(name)//'-'

  end subroutine Split_Phase_Filename


  !> Line 1 of a phase file: its kind and the ATLAS type word.
  !  condensed-dispersed | liquid-dispersed | solid-dispersed -> ICE/IGLOO; solid-bulk is refused.
  subroutine Read_Phase_Header(file, kind, word)
    use strings,         only: lowercase
    use hydraMI2_MPI,    only: File_Digest, Same_File_All
    use iso_fortran_env, only: int64
    implicit none
    character(len=*), intent(in)  :: file
    character(len=*), intent(out) :: kind, word
    character(len=llen_) :: line, low
    integer :: u, ios, err, q
    integer(int64) :: h(3)

    kind = ''; word = ''
    line = ''
    h = File_Digest( trim(file) )
    open(newunit=u, file=trim(file), status='old', action='read', iostat=err)
    ios = err
    if (err == 0) then
      read(u, '(A)', iostat=ios) line
      close(u)
    endif
    ! every rank read the same file (else every rank stops here, naming it), before the stops on what it read (a file
    ! no rank can open passes: every rank stops below)
    call Same_File_All( trim(file), h, absent=.true. )
    if (err /= 0) then
      write(*,'(A)') '[ERROR] [MI2] cannot open phase file '//trim(file)
      call MI2_Stop_All ()
    endif
    if (ios /= 0) then
      write(*,'(A)') '[ERROR] [MI2] phase file '//trim(file)//' is empty'
      call MI2_Stop_All ()
    endif
    low = lowercase(line)

    ! the type word is the first blank-delimited token; 'dispersed' must be tested before 'solid'
    q = 1
    do while (q <= len_trim(low) .and. low(q:q) /= ' ')
      q = q + 1
    enddo
    word = low(1:q-1)
    if (index(low, 'dispersed') > 0) then
      kind = 'condensed'
    elseif (index(low, 'ideal-gas') > 0) then
      kind = 'ideal-gas'
    elseif (index(low, 'solid') > 0) then
      write(*,'(A)') '[ERROR] [MI2] '//trim(file)//' is a SOLID BULK phase ("'//trim(word)//'"): hydra-MI2 '// &
                     'has no solid solver (use hydra-MF)'
      call MI2_Stop_All ()
    else
      write(*,'(A)') '[ERROR] [MI2] unknown phase type on line 1 of '//trim(file)//': "'//trim(line)//'"'
      call MI2_Stop_All ()
    endif

  end subroutine Read_Phase_Header

end module hydraMI2_Mod_Import
