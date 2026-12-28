!> hydra-MI2's input: input.ini read (Read_Inifile_MI2), re-read every [HYDRA-IO] ini-diter coupling steps
!  (Read_Inifile_MI2_Runtime), and what MI2 refuses or warns about in the solvers' own sections once their setup has
!  read them (Check_MOSE_Grid_Levels, Check_ICE_Grid_Levels, Check_Coupled_Inputs).
module hydraMI2_Read_Ini
  use hydraMI2_MPI, only: MI2_Stop_All, File_Digest, Same_File_All, Bcast_Text, mpi_is_root
  use iso_fortran_env, only: R8 => real64

  implicit none
  private
  public :: Read_Inifile_MI2, Read_Inifile_MI2_Runtime, Reread_At
  public :: Check_MOSE_Grid_Levels, Check_ICE_Grid_Levels, Check_Coupled_Inputs, Check_MOSE_Level1_Iter
  public :: Report_Schedule

contains

  !> MI2's input reader: the common registrations plus MI2's own, populating hydra_obj_* and
  !  hydra_MI2_obj from input.ini. Echoes the coupling schedule as resolved and refuses what MI2
  !  cannot run.
  subroutine Read_Inifile_MI2()
    use Finer,                only: file_ini
    use hydra_Read_Sim_Param, only: Register_Sim_Param
    use hydra_Read_IO,        only: Register_IO_Fields, Atomic_Output_Refusal
    use hydra_Read_Numerics,  only: Register_Numerics
    use hydra_Backend_INI,    only: Load_Ini, Scan_Ini
    use hydra_Config_Types_m, only: hydra_obj_multigrid
    use hydraMI2_Read_Params, only: Register_MI2_Params
    use iso_fortran_env,      only: int64
    implicit none
    type(file_ini) :: fini
    integer :: nmgl
    integer(int64) :: h(3)
    character(len=:), allocatable :: refusal

    h = File_Digest( 'input.ini' )
    call fini%load(filename='input.ini')
    ! every rank read the same file (else every rank stops here), before anything that can stop reads it
    call Same_File_All( 'input.ini', h )

    ! Size the common arrays and read the multigrid depth
    call Scan_Ini(fini, nmgl)
    ! Size the MI2 arrays before registration
    call Scan_Ini_MI2(fini)

    call Register_Sim_Param()
    call Register_IO_Fields()
    call Register_Numerics(nmgl)
    call Register_MI2_Params()
    call Release_Unused_Keys()

    call Load_Ini(fini)
    ! every rank read the same input.ini: a value refused stops every rank together
    refusal = Atomic_Output_Refusal()
    if ( len(refusal) > 0 ) then
      write(*,'(A)') refusal
      call MI2_Stop_All ()
    endif

    call Normalize_MI2_Params()

    ! Multigrid is not supported: IGLOO has no levels
    if (hydra_obj_multigrid%MGL > 1) then
      write(*,'(A,I0,A)') '[ERROR] hydra-MI2 does not support multigrid (HYDRA-Multigrid levels = ', &
                          hydra_obj_multigrid%MGL, '). IGLOO has no multigrid levels. Use levels = 1.'
      call MI2_Stop_All ()
    endif
    if (trim(hydra_obj_multigrid%cycle) /= 'none') then
      write(*,'(A)') '[ERROR] [HYDRA-Multigrid] cycle is available in hydra-AF and hydra-MF only: use cycle = none.'
      call MI2_Stop_All ()
    endif

  end subroutine Read_Inifile_MI2


  !> Hot re-read of input.ini every [HYDRA-IO] ini-diter coupling steps (0: never), so a long run
  !  can be steered without restarting: refreshes the values of the registered keys (sizes are not
  !  re-scanned); the running cycle and the later ones are checked again. Rank 0 reads the file and
  !  every rank parses its text, so a save of the file during the reading changes no rank's values
  !  against another's (FiNeR reads a file as this text: read_file, then the parse).
  subroutine Read_Inifile_MI2_Runtime(n_couple, n_cycle)
    use Finer,                   only: file_ini
    use stringifor,              only: string
    use hydra_Backend_INI,       only: Load_Ini
    use hydra_Config_Types_m,    only: hydra_obj_io
    use hydra_Input_Registry,    only: Validate_Registry
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    use hydraMI2_Shared_Step,    only: Check_Shared_Cycles
    implicit none
    integer, intent(in) :: n_couple      !> coupling step of the cycle
    integer, intent(in) :: n_cycle       !> the running cycle
    type(file_ini) :: fini
    type(string)   :: source
    character(len=:), allocatable :: text
    character(len=1024) :: out
    integer :: err

    if (.not. Reread_At(n_couple)) return

    text = ''
    if (mpi_is_root) then
      call source%read_file(file='input.ini', iostat=err)
      ! a file that cannot be read is parsed as an empty one: no value changes (a key the text leaves out, or
      ! whose value does not parse, keeps its value)
      if (err <= 0) text = source%chars()
    endif
    call Bcast_Text( text, 0 )
    call fini%load(source=text)
    call Load_Ini(fini)
    out = Validate_Registry()
    if (trim(out) /= '') then
      write(*,'(A)') trim(out)
      call MI2_Stop_All ()
    endif

    call Normalize_MI2_Params()
    call Check_Shared_Cycles(n_cycle)
    ! relaxation read again under a start on MOSE's coarse grids
    if (hydra_MI2_obj%coarse_start) call Check_Coarse_Start()

  end subroutine Read_Inifile_MI2_Runtime


  !> Coupling step n of a cycle reads input.ini again ([HYDRA-IO] ini-diter).
  logical function Reread_At(n) result(due)
    use hydra_Config_Types_m, only: hydra_obj_io
    implicit none
    integer, intent(in) :: n

    due = .false.
    if (hydra_obj_io%ini_diter > 0) due = mod(n, hydra_obj_io%ini_diter) == 0

  end function Reread_At


  !> The shared keys of solvers MI2 does not run (FUSS, the multigrid levels) are not required.
  subroutine Release_Unused_Keys()
    use hydra_Input_Registry, only: reg
    implicit none
    integer :: i

    do i = 1, reg%size
      if (reg%params(i)%name == 'FUSS-iter' .or. reg%params(i)%section == 'HYDRA-Multigrid') &
        reg%params(i)%required = .false.
    enddo

  end subroutine Release_Unused_Keys


  !> The key was given in a reading of input.ini (the registry's is_set, which a later reading without it keeps).
  logical function Key_Given(section, name) result(given)
    use hydra_Input_Registry, only: reg
    implicit none
    character(len=*), intent(in) :: section, name
    integer :: i

    given = .false.
    do i = 1, reg%size
      if (reg%params(i)%section == section .and. reg%params(i)%name == name) given = reg%params(i)%is_set
    enddo

  end function Key_Given


  !> Allocate the MI2 arrays at the length the file carries and record whether each key is present.
  subroutine Scan_Ini_MI2(fini)
    use Finer, only: file_ini
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    use hydra_Backend_INI,       only: Count_Values_Checked
    implicit none
    type(file_ini), intent(in) :: fini
    character(len=1024) :: line
    integer :: n

    associate(o => hydra_MI2_obj)

    ! --- ICE-iter, IGLOO-coupling: an absent key disables its solver and leaves a one-entry list ---
    o%run_ICE = fini%has_option(option_name='ICE-iter')
    n = 1
    if (o%run_ICE) n = max(Count_Values_Checked(fini,'HYDRA-Parameters','ICE-iter'), 1)
    if (allocated(o%ICE_iter)) deallocate(o%ICE_iter)
    allocate(o%ICE_iter(1:n))

    o%run_IGLOO = fini%has_option(option_name='IGLOO-coupling')
    n = 1
    if (o%run_IGLOO) then
      ! the section and the key must be there; the words are counted as Read_IGLOO_Coupling splits them
      n = Count_Values_Checked(fini,'HYDRA-Parameters','IGLOO-coupling')
      line = ''
      call fini%get(section_name='HYDRA-Parameters', option_name='IGLOO-coupling', val=line)
      n = max(Count_Words(line), 1)
    endif
    if (allocated(o%IGLOO_coupling)) deallocate(o%IGLOO_coupling)
    allocate(o%IGLOO_coupling(1:n))

    ! --- relaxation-coeff: one value, or one per cycle ---
    o%n_relax_given = 0
    if (fini%has_option(option_name='relaxation-coeff')) &
      o%n_relax_given = Count_Values_Checked(fini,'HYDRA-Parameters','relaxation-coeff')
    if (allocated(o%relCoeff_raw)) deallocate(o%relCoeff_raw)
    allocate(o%relCoeff_raw(1:max(o%n_relax_given,1)))

    end associate

  end subroutine Scan_Ini_MI2


  !> Cross-key normalisation and validation after the read: IGLOO-coupling's words, relaxation
  !  coefficients per cycle, cycle-length agreement with MOSE-iter.
  subroutine Normalize_MI2_Params()
    use hydra_Config_Types_m,    only: hydra_obj_sim_param
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj, IGLOO_NONE, IGLOO_SOURCES, IGLOO_EULER
    implicit none

    associate(o => hydra_MI2_obj)

    ! --- IGLOO-coupling: one word per cycle ---
    if (o%run_IGLOO) then
      call Read_IGLOO_Coupling(o%IGLOO_coupling_str, o%IGLOO_coupling)
    else
      o%IGLOO_coupling = IGLOO_NONE
    endif

    if (.not. o%run_ICE) o%ICE_iter = 0

    ! --- relaxation coefficients, one per cycle ---
    if (allocated(o%relCoeff)) deallocate(o%relCoeff)
    allocate(o%relCoeff(1:size(o%IGLOO_coupling)))

    if (o%relaxation) then
      if (o%n_relax_given <= 1) then
        ! absent or a single scalar -> broadcast
        o%relCoeff = o%relCoeff_raw(1)
      elseif (o%n_relax_given == size(o%IGLOO_coupling)) then
        o%relCoeff = o%relCoeff_raw(1:size(o%IGLOO_coupling))
      else
        write(*,'(A)') '[ERROR] HYDRA-Parameters: relaxation-coeff must have either 1 value or '// &
                       'one per IGLOO-coupling cycle.'
        call MI2_Stop_All ()
      endif
    else
      ! relaxation off: coefficient 1
      o%relCoeff = 1._R8
    endif

    ! --- [HYDRA-IO] sol-dcoupling, sol-diter, sol-dtime: hydra's common outputs when given ---
    o%dcoupling_given = Key_Given('HYDRA-IO', 'sol-dcoupling')
    o%diter_given     = Key_Given('HYDRA-IO', 'sol-diter') .or. Key_Given('HYDRA-IO', 'sol-dtime')
    if ( o%sol_dcoupling <= 0 .or. o%sol_diter <= 0 .or. .not. o%sol_dtime > 0._R8 ) then
      write(*,'(A)') '[ERROR] HYDRA-IO: sol-dcoupling, sol-diter and sol-dtime must be > 0.'
      call MI2_Stop_All ()
    endif

    ! --- cycle-length agreement: every list has one entry per cycle, as MOSE-iter ---
    call Same_Length_As_MOSE_Iter( 'ICE-iter',   size(o%ICE_iter),   o%run_ICE )
    call Same_Length_As_MOSE_Iter( 'IGLOO-coupling', size(o%IGLOO_coupling), o%run_IGLOO )
    call Same_Length_As_MOSE_Iter( 'N-coupling', size(hydra_obj_sim_param%N_Coupling), .true. )

    end associate

  contains

    !> IGLOO's coupling per cycle from the words of IGLOO-coupling: none, sources or euler, as many as cycles were
    !  read at the start (a re-read input.ini may change the words, not their number).
    subroutine Read_IGLOO_Coupling(line, mode)
      character(len=*), intent(in)  :: line
      integer,          intent(out) :: mode(:)
      character(len=:), allocatable :: word
      integer :: at, n, m

      at = 1
      n = 0
      do while (Next_Word(line, at, word))
        n = n + 1
        select case (word)
        case ('none');    m = IGLOO_NONE
        case ('sources'); m = IGLOO_SOURCES
        case ('euler');   m = IGLOO_EULER
        case default
          write(*,'(A)') '[ERROR] HYDRA-Parameters: IGLOO-coupling takes none, sources or euler, one per cycle: "'// &
                         word//'" is none of them.'
          call MI2_Stop_All ()
        end select
        if (n <= size(mode)) mode(n) = m
      enddo
      if (n /= size(mode)) then
        write(*,'(A,I0,A,I0,A)') '[ERROR] HYDRA-Parameters: IGLOO-coupling has ', n, ' values; it had ', size(mode), &
                                 ' when the run started.'
        call MI2_Stop_All ()
      endif

    end subroutine Read_IGLOO_Coupling

    !> Refuse a per-cycle list whose length is not that of MOSE-iter.
    subroutine Same_Length_As_MOSE_Iter(key, n, active)
      character(len=*), intent(in) :: key
      integer,          intent(in) :: n
      logical,          intent(in) :: active

      if (.not. active .or. n == size(hydra_obj_sim_param%MOSE_iter)) return
      write(*,'(A,I0,A,I0)') '[ERROR] HYDRA-Parameters: '//key//' has ', n, &
                             ' values but MOSE-iter has ', size(hydra_obj_sim_param%MOSE_iter)
      call MI2_Stop_All ()

    end subroutine Same_Length_As_MOSE_Iter

  end subroutine Normalize_MI2_Params


  !> The next word of line from position at on (at moves past it); false when there is none. Words are separated by
  !  any whitespace: blanks, tabs, line ends.
  logical function Next_Word(line, at, word) result(found)
    character(len=*),              intent(in)    :: line
    integer,                       intent(inout) :: at
    character(len=:), allocatable, intent(out)   :: word
    integer :: first

    do while (at <= len(line))
      if (.not. Is_Space(line(at:at))) exit
      at = at + 1
    enddo
    found = at <= len(line)
    if (.not. found) return
    first = at
    do while (at <= len(line))
      if (Is_Space(line(at:at))) exit
      at = at + 1
    enddo
    word = line(first:at-1)

  end function Next_Word


  !> How many words line holds (Next_Word's).
  integer function Count_Words(line) result(n)
    character(len=*), intent(in) :: line
    character(len=:), allocatable :: word
    integer :: at

    n = 0
    at = 1
    do while (Next_Word(line, at, word))
      n = n + 1
    enddo

  end function Count_Words


  logical pure function Is_Space(c)
    character, intent(in) :: c
    Is_Space = c == ' ' .or. iachar(c) == 9 .or. iachar(c) == 10 .or. iachar(c) == 13
  end function Is_Space


  !> The coupling schedule as MI2 resolved it, after clamping and defaulting: one item per cycle, the iterations of
  !  each solver that runs in it per coupling step and its time mode (a group of the Coupling section, hydra_MI2).
  subroutine Report_Schedule()
    use hydra_Config_Types_m,    only: hydra_obj_sim_param
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj, IGLOO_NONE
    use hydraMI2_Shared_Step,    only: Shares_Step, Step_Stages, IGLOO_Shares, Step_Group
    use MOSE_Config_Types_m,     only: MOSE_time_scheme => obj_time_scheme
    use hydra_Mod_Print,         only: Print_Group, Print_Item, Print_More
    implicit none
    character(len=256) :: what
    character(len=16)  :: a, b
    character(len=2)   :: sep
    character(len=*), parameter :: MODE(0:2) = [character(len=24) :: '', ' (source)', ' (Eulerian)']
    integer :: c, n

    n = size(hydra_obj_sim_param%MOSE_iter)
    call Print_Group('Schedule', first=.true.)
    write(a,'(I0)') n
    call Print_Item('Cycles', trim(a))
    do c = 1, n
      write(a,'(I0)') c
      write(b,'(I0)') hydra_obj_sim_param%N_Coupling(c)
      what = trim(b)//' coupling step'//trim(merge('s:', ': ', hydra_obj_sim_param%N_Coupling(c) /= 1))
      sep = ''
      if (hydra_obj_sim_param%MOSE_iter(c) > 0) then
        write(b,'(I0)') hydra_obj_sim_param%MOSE_iter(c)
        what = trim(what)//trim(sep)//' MOSE '//trim(b)
        sep = ', '
      endif
      if (hydra_MI2_obj%run_IGLOO) then
        if (hydra_MI2_obj%IGLOO_coupling(c) /= IGLOO_NONE) then
          what = trim(what)//trim(sep)//' IGLOO'//trim(MODE(hydra_MI2_obj%IGLOO_coupling(c)))
          sep = ', '
        endif
      endif
      if (hydra_MI2_obj%run_ICE) then
        if (hydra_MI2_obj%ICE_iter(c) > 0) then
          write(b,'(I0)') hydra_MI2_obj%ICE_iter(c)
          what = trim(what)//trim(sep)//' ICE '//trim(b)
        endif
      endif
      call Print_Item('Cycle '//trim(a), trim(what))
      if (IGLOO_Shares(c)) then
        write(b,'(I0)') Step_Stages(c)
        call Print_More(Step_Group(c)//' share each time step, stage by stage ('//trim(b)//' stage'// &
                        trim(merge('s)', ') ', Step_Stages(c) > 1)))
      elseif (Shares_Step(c)) then
        if (Step_Stages(c) > 1) then
          write(b,'(I0)') Step_Stages(c)
          call Print_More('MOSE and ICE share each time step, stage by stage (RK'//trim(b)//')')
        else
          call Print_More('MOSE and ICE share each time step, first order')
        endif
      elseif (hydra_obj_sim_param%MOSE_iter(c) == 0) then
        continue
      elseif (MOSE_time_scheme%time_accurate) then
        call Print_More('MOSE in physical time')
      else
        call Print_More('steady: pseudo-time')
      endif
    enddo
    if (hydra_MI2_obj%run_IGLOO) then
      if (hydra_MI2_obj%relaxation) then
        write(a,'(F6.3)') hydra_MI2_obj%relCoeff(1)
        call Print_Item('Relaxation of IGLOO''s sources', trim(adjustl(a))//merge(' ...', '    ', &
                        size(hydra_MI2_obj%relCoeff) > 1))
      else
        call Print_Item('Relaxation of IGLOO''s sources', 'off')
      endif
    endif
    call Report_Outputs()

  end subroutine Report_Schedule


  !> The outputs of the run: each solver's own interval, IGLOO's cycle ends and the common outputs of [HYDRA-IO] (an
  !  item of the Coupling section).
  subroutine Report_Outputs()
    use hydra_Config_Types_m,    only: hydra_obj_sim_param
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    use hydraMI2_Shared_Step,    only: Shares_Step, IGLOO_Shares, iglooTA, FROZEN_WRITES
    use hydra_Mod_Print,         only: Print_Item, Print_More
    implicit none
    character(len=:), allocatable :: text
    character(len=32) :: a
    integer :: c

    call Print_Item('Outputs', 'each solver at its own interval ([MOSE-IO], [ICE-IO] sol-diter, sol-dtime)')
    if ( any( [( IGLOO_Shares(c), c = 1, size(hydra_obj_sim_param%MOSE_iter) )] ) ) then
      if ( FROZEN_WRITES ) then
        call Print_More('a time-accurate IGLOO at the common outputs once its parcels have a time, and at the end of the run')
      else
        call Print_More('a time-accurate IGLOO at the common outputs of the cycles it shares once its parcels have a time, '// &
                        'and at the end of the run')
      endif
    elseif ( hydra_MI2_obj%run_IGLOO .and. iglooTA ) then
      call Print_More('no IGLOO file: a time-accurate IGLOO frozen in every cycle')
    elseif ( hydra_MI2_obj%run_IGLOO ) then
      call Print_More('IGLOO at the end of each cycle in which it sweeps')
    endif
    if ( hydra_MI2_obj%dcoupling_given ) then
      write(a,'(I0)') hydra_MI2_obj%sol_dcoupling
      call Print_More('MOSE, ICE and IGLOO every '//trim(a)//' coupling steps of the run ([HYDRA-IO] sol-dcoupling)')
    endif
    if ( .not. hydra_MI2_obj%diter_given ) return
    if ( .not. any( [( Shares_Step(c), c = 1, size(hydra_obj_sim_param%MOSE_iter) )] ) ) then
      call Print_More('[HYDRA-IO] sol-diter, sol-dtime time the shared steps only: this run has none')
      return
    endif
    text = 'MOSE, ICE and a time-accurate IGLOO in the shared steps'
    if ( Key_Given('HYDRA-IO', 'sol-diter') ) then
      write(a,'(I0)') hydra_MI2_obj%sol_diter
      text = text//', every '//trim(a)//' MOSE iterations'
    endif
    if ( Key_Given('HYDRA-IO', 'sol-dtime') ) then
      write(a,'(ES10.3)') hydra_MI2_obj%sol_dtime
      text = text//', every '//trim(adjustl(a))//' s'
    endif
    call Print_More(text//' ([HYDRA-IO])')

  end subroutine Report_Outputs


  ! ---------------------------------------------------------------------------------------------
  ! The solvers' own sections, after their setup
  ! ---------------------------------------------------------------------------------------------

  !> MOSE's grid levels, after MOSE's setup. A start on its coarse grids (a level<m>-iter > 0, m > 1) runs as MOSE
  !  alone runs it: the coupler hands the condensed solvers the finest grid filled from the level MOSE steps and adds
  !  their sources to that level (coarse_start). Otherwise MOSE steps its finest grid, the one the coupler hands the
  !  condensed solvers, from the first iteration (its multigrid cycle alone).
  subroutine Check_MOSE_Grid_Levels ()
    use MOSE_Config_Types_m,     only: MOSE_multigrid => obj_multigrid
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    implicit none

    if ( MOSE_multigrid%MGL <= 1 ) return
    call Check_MOSE_Level1_Iter()
    hydra_MI2_obj%coarse_start = any( MOSE_multigrid%iter_threshold(2:MOSE_multigrid%MGL) > 0 )
    if ( hydra_MI2_obj%coarse_start ) then
      call Check_Coarse_Start()
      write(*,'(A,I0,A)') ' MI2: MOSE starts on its coarse grids (levels = ', MOSE_multigrid%MGL, '): the coupler '// &
        'hands IGLOO and ICE the gas of the finest grid, filled from the level MOSE steps, and adds their sources to '// &
        'that level summed over its sub-cells'
      return
    endif
    MOSE_multigrid%MG_level = 1
    if ( trim(MOSE_multigrid%cycle) /= 'none' ) write(*,'(A,I0,A)') ' MI2: MOSE''s multigrid cycle on ', &
      MOSE_multigrid%MGL, ' levels: MOSE steps its finest grid from the first iteration; a coarse level takes the '// &
      'condensed solvers'' sources in the residual MOSE restricts to it'

  end subroutine Check_MOSE_Grid_Levels


  !> MOSE's grid levels without level1-iter, refused: at MOSE's set-up, and after MOSE reads input.ini again.
  subroutine Check_MOSE_Level1_Iter ()
    use MOSE_Config_Types_m, only: MOSE_multigrid => obj_multigrid
    implicit none

    if ( MOSE_multigrid%MGL <= 1 ) return
    if ( MOSE_multigrid%iter_threshold(1) <= 0 ) then
      write(*,'(A)') ' [ERROR] MI2: [MOSE-Multigrid] level1-iter is not set: with levels > 1 it is the iteration '// &
        'limit of MOSE''s finest grid, and with its default (0) the gas makes one iteration per coupling step'
      call MI2_Stop_All ()
    endif

  end subroutine Check_MOSE_Level1_Iter


  !> A start on MOSE's coarse grids where the coupler does not follow it: a time-accurate run (MOSE does not carry the
  !  physical time across levels), and IGLOO's relaxation (its store is cell by cell of the level MOSE steps). At
  !  MOSE's set-up, and after input.ini is read again.
  subroutine Check_Coarse_Start ()
    use MOSE_Config_Types_m,     only: MOSE_time_scheme => obj_time_scheme, MOSE_sim => obj_sim_param
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    implicit none
    character(len=*), parameter :: E = ' [ERROR] MI2: [MOSE-Multigrid] level<m>-iter > 0 (m > 1) starts MOSE on its '// &
                                       'coarse grids, '

    if ( MOSE_time_scheme%time_accurate .or. MOSE_sim%HYDRA_time_accurate ) then
      write(*,'(A)') E//'and the run is time-accurate ([MOSE-Numerics] time-accurate = true): MOSE does not carry the '// &
        'physical time from one level to the next. Set level<m>-iter = 0 for every m > 1 (levels = 1), or run steady'
      call MI2_Stop_All ()
    endif
    if ( hydra_MI2_obj%run_IGLOO .and. hydra_MI2_obj%relaxation ) then
      write(*,'(A)') E//'and relaxation = true blends each coupling step''s IGLOO sources with the last step''s, cell by '// &
        'cell of the level MOSE steps, which changes at each switch of level. Set relaxation = false, or '// &
        'level<m>-iter = 0 for every m > 1'
      call MI2_Stop_All ()
    endif

  end subroutine Check_Coarse_Start


  !> ICE's grid levels, after ICE's setup: the coupler hands the gas to ICE's finest level and takes ICE's source from
  !  it, so ICE runs on one level.
  subroutine Check_ICE_Grid_Levels ()
    use ICE_Config_Types_m, only: ICE_multigrid => obj_multigrid
    implicit none

    if ( ICE_multigrid%MGL <= 1 ) return
    write(*,'(A,I0,A)') ' [ERROR] MI2: [ICE-Multigrid] levels = ', ICE_multigrid%MGL, ': the coupler exchanges with '// &
      'ICE''s finest grid only, which a coarse level does not step. Use levels = 1'
    call MI2_Stop_All ()

  end subroutine Check_ICE_Grid_Levels


  !> After every solver's setup: a cycle that cannot advance MOSE and ICE (and IGLOO) together in physical time, and
  !  the Eulerian coupling of an IGLOO material that converts, are refused; a material both condensed solvers run and
  !  burn with two models is warned about.
  subroutine Check_Coupled_Inputs ( IGLOO )
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj, IGLOO_EULER
    use hydraMI2_Chemistry,      only: chemIGLOO
    use hydraMI2_Shared_Step,    only: Check_Shared_Cycles
    use IGLOO_module,            only: obj_IGLOO
    implicit none
    type(obj_IGLOO), intent(in) :: IGLOO

    call Check_Shared_Cycles( 1 )

    if ( chemIGLOO%active .and. any(hydra_MI2_obj%IGLOO_coupling == IGLOO_EULER) ) then
      write(*,'(A)') ' [ERROR] MI2: an IGLOO material evaporates or burns and a cycle has IGLOO-coupling = euler: '// &
        'the Eulerian coupling hands the gas momentum and energy only. Use sources in every cycle that runs IGLOO'
      call MI2_Stop_All ()
    endif

    if ( hydra_MI2_obj%run_ICE .and. hydra_MI2_obj%run_IGLOO ) call Check_Burning_Models( IGLOO )

  end subroutine Check_Coupled_Inputs


  !> A warning for each material that ICE and IGLOO both run and burn with two models.
  subroutine Check_Burning_Models ( IGLOO )
    use ICE_Config_Types_m, only: ICE_condensed => obj_condensed
    use IGLOO_module,       only: obj_IGLOO
    implicit none
    type(obj_IGLOO), intent(in) :: IGLOO
    ! the two solvers number their models alike (COMB_BECKSTEAD = 1, COMB_DIRECT = 2)
    character(len=9), parameter :: MODEL(0:2) = ['none     ', 'Beckstead', 'direct   ']
    integer :: mi, mg

    do mi = 1, size(ICE_condensed)
      do mg = 1, size(IGLOO%material)
        if ( trim(adjustl(ICE_condensed(mi)%name)) /= trim(adjustl(IGLOO%material(mg)%matName)) ) cycle
        if ( IGLOO%material(mg)%ngroups == 0 ) cycle
        if ( ICE_condensed(mi)%combSelect == IGLOO%material(mg)%combSelect ) cycle
        write(*,'(A)') ' [WARNING] MI2: material '//trim(adjustl(ICE_condensed(mi)%name))//' burns as '// &
          trim(MODEL(ICE_condensed(mi)%combSelect))//' in ICE and as '//trim(MODEL(IGLOO%material(mg)%combSelect))// &
          ' in IGLOO (combustion in [ICE-Physics] and in [IGLOO-Physics])'
      enddo
    enddo

  end subroutine Check_Burning_Models

end module hydraMI2_Read_Ini
