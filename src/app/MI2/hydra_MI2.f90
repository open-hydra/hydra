!>
!> hydra-MI2 -- MOSE (Eulerian gas) + ICE (Eulerian condensed) + IGLOO (Lagrangian) coupler.
!> MPI + OpenMP: MOSE's partition of the blocks is ICE's (and IGLOO's); on one rank it runs as an OpenMP program.
!>
!> A run is a list of cycles, one per entry of the MOSE-iter / N-coupling / ICE-iter / IGLOO-coupling
!> lists of [HYDRA-Parameters]. A cycle is N-coupling coupling steps, and a coupling step is
!>   MOSE  : MOSE-iter iterations, the condensed solvers' sources injected at every Runge-Kutta stage
!>   IGLOO : one sweep on the new gas state   (IGLOO-coupling: none, sources, euler)
!>   ICE   : ICE-iter iterations on the new gas state
!> A solver that does not run in a cycle leaves its last sources in force: MOSE keeps reading them.
!> Where MOSE and ICE run together in physical time, a coupling step is one time step that both take, ICE first;
!> with RK2 or RK3, stage by stage (hydraMI2_Shared_Step). A time-accurate IGLOO shares the step with MOSE the same
!> way, stage by stage at MOSE's stages.
!> When MOSE starts on its coarse grids, IGLOO and ICE see the finest grid filled from the level MOSE steps.
!>
!> This file is the schedule. The input and its refusals are in hydraMI2_Read_Ini; the exchange, and what lands
!> between solver steps (ICE's removals, IGLOO's generated mass), in hydraMI2_Mod_Coupling; the restart rules and ICE's
!> hand-off in hydraMI2_Restart; the books and the log's report lines in hydraMI2_Report.
!>
program hydra_MI2_program
  use iso_fortran_env, only: R8 => real64
#if defined (_OPENMP)
  use omp_lib
#endif
  use hydra_Config_Types_m,    only: hydra_obj_sim_param
  use hydraMI2_Config_Types_m, only: hydra_MI2_obj, IGLOO_NONE
  use hydra_Build_Stamp,       only: hydra_built
  use hydraMI2_MPI,            only: MI2_MPI_Init, MI2_MPI_Finalize, MI2_Stop_All, mpi_size_, block_owner, Check_Owners
  use hydra_Mod_Print,         only: Print_Header, Execution_Text, Print_Section, Print_Close, Print_Marker, &
                                     Print_Game_Over
  use hydraMI2_Read_Ini,       only: Read_Inifile_MI2, Read_Inifile_MI2_Runtime, Check_MOSE_Grid_Levels,    &
                                     Check_ICE_Grid_Levels, Check_Coupled_Inputs, Check_MOSE_Level1_Iter, &
                                     Report_Schedule, Reread_At
  use hydraMI2_Mod_Import,     only: Find_Phases, Take_Phase, Report_Phases
  use hydraMI2_Mod_Coupling,   only: source_state_t, removals_t, gen_t, handRates, genIGOn, mdotHanded, nHanded, &
                                     Check_Shortage, handed_t, IGLOO_Handed, Add_Handed, ICE_Gas_Carrier, &
                                     Setup_ICE_Coupling, Setup_IGLOO_Coupling, Set_IGLOO_Switches, Gas_Field_For_IGLOO, &
                                     MOSExIGLOO, MOSExICE, IGLOOxMOSE, ICExMOSE, Check_IGLOO_Sources, Check_ICE_Sources, &
                                     Open_Removals, Close_Removals, After_ICE_Step, ICE_Block_Mean,                   &
                                     Take_ICE_Removals, Add_ICE_Means,                                                &
                                     IGLOO_Gen_Accumulate, IGLOO_Gen_Deliver, Before_MOSE_Iteration, Fill_Finest_Grid, &
                                     Evaluate_Gas_Once
  use hydraMI2_Law_Channels,   only: Read_Law_Channels, Law_Step_Start, Law_After_Iteration, Law_After_MOSE,       &
                                     Law_After_IGLOO, LawxMOSE, lawsOn
  use hydraMI2_Shared_Step,    only: Shares_Step, Align_Clocks, Set_Shared_Step, Run_Time_Reached, Step_Stages, &
                                     Last_Stage_Weight, Set_IGLOO_Clock, ICE_Shares, IGLOO_Shares, Stage_Weight, &
                                     Align_IGLOO_Clock, Step_Group, Check_Step_Clocks, Check_Clocks, iglooClock, &
                                     FROZEN_WRITES
  use hydraMI2_Restart,        only: Setup_Restart, Remove_Stale_Handoff, Note_Outputs, Save_Handoff_If_Fields_Current, &
                                     Write_ICE_Exchange, Made_No_Iteration, Output_Current, Restore_Relaxation, &
                                     Remove_Stale_Relaxation, Save_Relaxation_If_Field_Current, Write_Relaxation, &
                                     Check_IGLOO_Restart, Remove_Stale_Population, Save_Population_If_Field_Current, &
                                     Write_Population, Clean_Coupler_Files
  use hydraMI2_Report,         only: Report_Start, Report_Grids, Report_Frozen_Sources, Report_Values, Report_Inlet,                &
                                     Report_Block_Start, Report_Block_End, Report_End, Report_Coarse_Sources, &
                                     Report_Parcels
  use hydraMI2_Output,         only: Common_Output, Hydra_Output_Due, Write_MOSE_Output, Write_ICE_Output, &
                                     IGLOO_Output_Tag

  use MOSE_Advanced_Types_m, only: MOSE_simulation_type, MOSE_domain_type
  use MOSE_Config_Types_m,   only: MOSE_obj_sim_param => obj_sim_param, MOSE_obj_multigrid => obj_multigrid, &
                                   MOSE_obj_io => obj_io
  use MOSE_Procedures_m,     only: MOSE_type

  use ICE_Advanced_Types_m,  only: ICE_simulation_type
  use ICE_Config_Types_m,    only: ICE_obj_sim_param => obj_sim_param
  use ICE_Procedures_m,      only: ICE_type

  use IGLOO_module,          only: obj_IGLOO
  use IGLOO_Mod_Step,        only: IGLOO_time_accurate => time_accurate

  implicit none

  type(MOSE_type)            :: MOSE
  type(MOSE_simulation_type) :: MOSE_simulation
  type(ICE_type)             :: ICE
  type(ICE_simulation_type)  :: ICE_simulation
  type(obj_IGLOO)            :: IGLOO
  !> The sources each condensed solver last produced: what MOSE reads at every Runge-Kutta stage.
  type(source_state_t) :: IGLOO_src, ICE_src
  !> Where the run is: the cycle, the coupling step of the cycle, the MOSE iteration of the step.
  integer :: n_cycle, n_couple, i_MOSE
  !> The solver made the iteration the schedule gives as its last of the run (its postprocess is the end-of-run output).
  logical :: MOSE_ended = .false., ICE_ended = .false.
  !> MOSE, advanced together in physical time with ICE or IGLOO, has reached the end of the run before the schedule's.
  logical :: timeEnded = .false.
  !> The coupling steps of the run, counted over its cycles; the current one is a common output of sol-dcoupling.
  integer :: n_step = 0
  logical :: commonOut = .false.
  !> MOSE wrote its solution of the step's end in this coupling step: IGLOO's files of the step take its number.
  logical :: MOSE_stepOut = .false.
  !> IGLOO's last sweep was the run's last as the schedule then stood; the tag of its files.
  logical :: sweptLast = .true.
  character(len=:), allocatable :: lastTag
  !> IGLOO's last sweep: its coupling step, whether it wrote its files; the last sweep that wrote: its step and tag.
  integer :: sweepStep = 0, wroteStep = 0
  logical :: sweepWrote = .false.
  character(len=:), allocatable :: wroteTag

  ! ---------------------------------------------------------------------------
  ! Setup
  ! ---------------------------------------------------------------------------
  call MI2_MPI_Init()          ! MPI: MOSE starts it, ICE and IGLOO take its ranks (one rank: nothing)
  call Set_Threads()

  call Read_Inifile_MI2()      ! input.ini -> hydra_obj_*, hydra_MI2_obj; echoes the schedule
  call Find_Phases()           ! the phase files of INPUT, and the gas to MOSE
  call Setup_Solvers()

  ! ---------------------------------------------------------------------------
  ! Coupling cycles
  ! ---------------------------------------------------------------------------
  do n_cycle = 1, size(hydra_obj_sim_param%MOSE_iter)
    call Print_Marker( Cycle_Text(n_cycle) )

    ! the coupling-step count ends a cycle: a solver that meets its own stop condition ends its part of the step, not
    ! the run. Where MOSE shares its steps with ICE or IGLOO, the end time ends the run, and so does MOSE's or ICE's
    ! own condition
    n_couple = 0
    do
      if ( Shares_Step(n_cycle) ) then
        timeEnded = Run_Time_Reached( MOSE_simulation%domain(1)%time, hydra_obj_sim_param%time_threshold )
        if ( timeEnded ) exit
      endif
      n_couple = n_couple + 1
      n_step   = n_step + 1
      call Read_Inifile_MI2_Runtime( n_couple, n_cycle )
      ! MOSE and ICE still on one clock: ICE reads its own input.ini again during the run
      call Check_Clocks( n_cycle )
      ! a common output of sol-dcoupling, as input.ini now gives it
      commonOut = Common_Output( n_step )

      if ( Shares_Step(n_cycle) ) then
        call Advance_Together()
        if ( timeEnded .or. n_couple >= hydra_obj_sim_param%N_Coupling(n_cycle) ) exit
        cycle
      endif

      ! the imports of the condensed solvers, and the mass channels' rates, on the state the step starts from
      call Law_Step_Start( MOSE_simulation%domain(1), ICE_simulation, IGLOO, IGLOO_Sweeps() )
      call Advance_MOSE()
      if ( hydra_MI2_obj%run_IGLOO ) call Advance_IGLOO()
      if ( lawsOn .and. IGLOO_Sweeps() ) &
        call Law_After_IGLOO( MOSE_simulation%domain(1), ICE_simulation, IGLOO )
      if ( hydra_MI2_obj%run_ICE )   call Advance_ICE()

      if ( n_couple >= hydra_obj_sim_param%N_Coupling(n_cycle) ) exit
    enddo
    if ( timeEnded ) exit
  enddo
  if ( timeEnded ) write(*,'(A,ES15.7,A)') ' [MI2] the run ends at ', MOSE_simulation%domain(1)%time, ' s'

  call Final_Postprocess()

  call Print_Game_Over()
  call MI2_MPI_Finalize()


contains

  !> The marker of cycle c: its number, and its steps or the end time it runs to.
  function Cycle_Text ( c ) result( text )
    integer, intent(in) :: c
    character(len=:), allocatable :: text
    character(len=32) :: a, b, n

    write(a,'(I0)') c
    write(b,'(I0)') size(hydra_obj_sim_param%MOSE_iter)
    write(n,'(I0)') hydra_obj_sim_param%N_Coupling(c)
    text = 'Cycle '//trim(a)//' of '//trim(b)//': up to '//trim(n)//' coupling steps'
    if ( Shares_Step(c) ) then
      write(n,'(ES10.3)') hydra_obj_sim_param%time_threshold
      if ( hydra_obj_sim_param%time_threshold < 1.e29_R8 ) text = text//', to t = '//trim(adjustl(n))//' s'
    endif

  end function Cycle_Text


  !> Thread count, handed to the solvers; the header of the run, which reports it.
  subroutine Set_Threads()
    implicit none
    integer :: nthreads

#if defined (_OPENMP)
    ! the team size of a parallel region, written by one thread
    !$omp parallel
    !$omp single
    nthreads = OMP_GET_NUM_THREADS()
    !$omp end single
    !$omp end parallel
#else
    nthreads = 1
#endif
    call Print_Header( 'MI2', 'MOSE (gas) + ICE (Eulerian drops) + IGLOO (Lagrangian parcels)', hydra_built, &
                       Execution_Text(nthreads, mpi_size_) )
    MOSE_obj_sim_param%nthreads = nthreads
    ICE_obj_sim_param%nthreads  = nthreads

  end subroutine Set_Threads


  !> Set up MOSE, then each enabled condensed solver on MOSE's gas field with its side of the coupler; then what a
  !  restart reads back, the checks that need every solver's inputs and the baseline of the books.
  subroutine Setup_Solvers()
    use Lib_ORION_data,     only: orion_data
    use ICE_Global_m,       only: ICE_phase_prefix, ICE_gas_by_coupler
    use ICE_Config_Types_m, only: ICE_atomic_default
    use MOSE_Config_Types_m, only: MOSE_atomic_default
    use IGLOO_variables,    only: IGLOO_phase_prefix, IGLOO_atomic_default
    use hydra_Config_Types_m, only: hydra_obj_io
    implicit none
    type(orion_data) :: gas_for_igloo, ice_carrier

    ! ICE must know it is two-way coupled before setup (it then fills cond_phase%source)
    ICE_obj_sim_param%twcoupled = hydra_MI2_obj%run_ICE
    ! the gas phase and the species a burnt mass becomes are the coupler's
    ICE_gas_by_coupler = hydra_MI2_obj%run_ICE
    ! [HYDRA-IO] atomic-output is the default of each solver whose own key is absent
    MOSE_atomic_default  = hydra_obj_io%atomic_output
    ICE_atomic_default   = hydra_obj_io%atomic_output
    IGLOO_atomic_default = hydra_obj_io%atomic_output

    call MOSE%setup( MOSE_simulation )
    call Check_MOSE_Grid_Levels()
    ! MOSE's coarse levels with a condensed solver on more than one rank: refused
    if ( mpi_size_ > 1 .and. MOSE_obj_multigrid%MGL > 1 .and. (hydra_MI2_obj%run_ICE .or. hydra_MI2_obj%run_IGLOO) ) then
      write(*,'(A)') ' [ERROR] MI2: [MOSE-Multigrid] levels > 1 with ICE or IGLOO on more than one MPI rank is '// &
        'refused: run on one rank, or with levels = 1'
      call MI2_Stop_All()
    endif

    if ( hydra_MI2_obj%run_ICE ) then
      ! ICE's gas carrier, the same at every rank count: MOSE's blocks and mesh (rank 0's), ICE's 10 variables zero
      call ICE_Gas_Carrier( MOSE_simulation%IOfield(1), ice_carrier )
      ! ICE takes MOSE's partition of the blocks, at both of its partition_blocks calls (one rank: all on rank 0)
      call ICE%setup( ICE_simulation, ice_carrier, owner=block_owner )
      call Take_Phase( 'ICE', ICE_phase_prefix )
      call Check_ICE_Grid_Levels()
      call Check_Owners( 'ICE' )
    endif

    call Setup_Restart( ICE_simulation, ICE_src%ready )

    if ( hydra_MI2_obj%run_ICE ) call Setup_ICE_Coupling( ICE_simulation%domain(1) )

    ! IGLOO%setup includes the reset_state of the first sweep
    if ( hydra_MI2_obj%run_IGLOO ) then
      ! IGLOO takes MOSE's partition of the blocks (before its set-up)
      if ( mpi_size_ > 1 ) call IGLOO%set_block_owner( block_owner )
      call Gas_Field_For_IGLOO( MOSE_simulation%domain(1), MOSE_simulation%IOfield(1), gas_for_igloo )
      call IGLOO%setup( gas_for_igloo )
      call Set_IGLOO_Clock( IGLOO_time_accurate(IGLOO) )
      ! a steady IGLOO on more than one rank: refused (its sweep does not run on the blocks of each rank)
      if ( mpi_size_ > 1 .and. .not. IGLOO_time_accurate(IGLOO) ) then
        write(*,'(A)') ' [ERROR] MI2: a steady IGLOO ([IGLOO-Numerics] time-accurate = false) on more than one MPI '// &
          'rank is not available yet: run this case on one rank'
        call MI2_Stop_All()
      endif
      call Take_Phase( 'IGLOO', IGLOO_phase_prefix )
      call Setup_IGLOO_Coupling( MOSE_simulation%domain(1), IGLOO )
      ! a restart: a time-accurate IGLOO's population read back, or IGLOO's restart rule
      call Check_IGLOO_Restart( IGLOO, MOSE_simulation%domain(1)%time )
      ! a MOSE restart: the under-relaxation store of its gas field, or the first source taken whole
      call Restore_Relaxation()
    endif

    call Check_Coupled_Inputs( IGLOO )
    call Read_Law_Channels( MOSE_simulation%domain(1), IGLOO )
    call Report_Start( MOSE_simulation, ICE_simulation, IGLOO )

    ! what the run couples, once every solver is set up
    call Print_Section( 'Coupling' )
    call Report_Schedule()
    call Report_Phases()
    call Report_Grids( MOSE_simulation, ICE_simulation, IGLOO )
    call Print_Close()

    ! past every set-up refusal: a new ICE run drops the hand-off an earlier run left
    call Remove_Stale_Handoff()
    call Remove_Stale_Relaxation()
    if ( hydra_MI2_obj%run_IGLOO ) call Remove_Stale_Population( IGLOO )
    ! every run, the restarts too: the temporary files of the coupler's files a stopped run left
    call Clean_Coupler_Files()

  end subroutine Setup_Solvers


  !> MOSE's part of a coupling step: MOSE-iter iterations under the sources in force; around them, ICE's stored
  !  removals and IGLOO's generated mass handed on, and the books and the report of what the block handed the gas.
  subroutine Advance_MOSE()
    implicit none
    type(removals_t) :: removals
    type(gen_t)      :: gen
    integer :: nIter, nRun, itermaxKept, level, num0
    logical :: lastIter, rebuilt

    nIter = hydra_obj_sim_param%MOSE_iter(n_cycle)
    call Report_Frozen_Sources( IGLOO_src, ICE_src, n_cycle, n_couple )
    call Report_Block_Start( MOSE_simulation%domain(1) )

    ! the removals ICE stores reach the gas over this block (ICExMOSE): as the rate of the store, or 1/nIter of it per
    ! iteration when both solvers are time-accurate
    if ( hydra_MI2_obj%run_ICE ) &
      call Open_Removals( MOSE_simulation%domain(1), ICE_src%ready, nIter, removals )

    if ( MOSE_ended .and. nIter > 0 ) call Resumed( 'MOSE', MOSE_ended )
    MOSE_obj_sim_param%TODO = 1
    nRun = 0
    num0 = MOSE_obj_io%output_number
    level = MOSE_obj_multigrid%MG_level
    do i_MOSE = 1, nIter
      if ( MOSE_obj_sim_param%TODO > 2 ) exit
      ! the run's last MOSE iteration ends on MOSE's own iteration limit (TODO = 3), as a run of MOSE alone: its
      ! postprocess is the end-of-run output
      lastIter = Last_Of_Run( hydra_obj_sim_param%MOSE_iter, i_MOSE )
      ! the level this iteration steps: the finest grid, or a coarser one while MOSE starts on its coarse grids
      level = MOSE_obj_multigrid%MG_level
      if ( lastIter .and. level == 1 ) then
        itermaxKept = MOSE_simulation%domain(1)%itermax
        MOSE_simulation%domain(1)%itermax = MOSE_obj_sim_param%iter_from_call + 1
      endif
      ! on a coarse level, the condensed sources in force restricted to it when they or the level changed
      call Before_MOSE_Iteration( MOSE_simulation, IGLOO, ICE_simulation, IGLOO_src, ICE_src, lawsOn, rebuilt )
      if ( rebuilt ) call Report_Coarse_Sources( MOSE_simulation, level, IGLOO, ICE_simulation, IGLOO_src, ICE_src )
      call MOSE%solve( MOSE_simulation, MOSE_external_routine )
      call Check_Shortage()
      if ( lastIter ) then
        if ( level == 1 ) then
          MOSE_simulation%domain(1)%itermax = itermaxKept
        else
          ! MOSE ends a run on its finest grid only (a coarse level's limit switches levels): the coupler ends it
          MOSE_obj_sim_param%TODO = 3
        endif
        MOSE_ended = .true.
      endif
      nRun = nRun + 1
      if ( lawsOn ) call Law_After_Iteration( MOSE_simulation%domain(level) )
      if ( genIGOn .and. IGLOO_src%ready .and. .not. IGLOO_src%eulerian ) &
        call IGLOO_Gen_Accumulate( MOSE_simulation%domain(level), IGLOO )
      if ( MOSE_obj_sim_param%TODO <= 2 ) call MOSE%postprocess( MOSE_simulation )
      ! MOSE's postprocess reads input.ini again at its own interval
      call Check_MOSE_Level1_Iter()
      call Note_Outputs()
      ! the field MOSE has just written, if any, takes IGLOO's under-relaxation store with it, and a time-accurate
      ! IGLOO's population (a cycle where it does not take the step): after IGLOO's outputs if a common output follows
      if ( hydra_MI2_obj%run_IGLOO ) call Save_Relaxation_If_Field_Current()
      if ( hydra_MI2_obj%run_IGLOO .and. .not. (commonOut .and. i_MOSE == nIter) ) &
        call Save_Population_If_Field_Current( IGLOO )
    enddo

    ! a common output: MOSE's solution of the step's end, the state its own output would have written; not after a
    ! block whose last iteration stepped a coarse level (level: that iteration's; MG_level may be lowered since)
    if ( commonOut .and. level == 1 ) call MOSE_Step_Output()
    MOSE_stepOut = MOSE_obj_io%output_number /= num0 .and. Output_Current('MOSE')
    ! a time-accurate IGLOO sitting this cycle out writes at a common output; its population then follows MOSE's field
    if ( commonOut ) then
      if ( .not. MOSE_ended ) call TA_IGLOO_Output( IGLOO_Output_Tag( .false., MOSE_stepOut, n_step ), .false. )
      if ( hydra_MI2_obj%run_IGLOO ) call Save_Population_If_Field_Current( IGLOO )
    endif

    ! the gas the coupler reads from here on is the finest grid's
    call Fill_Finest_Grid( MOSE_simulation )

    if ( hydra_MI2_obj%run_ICE ) call Close_Removals( MOSE_simulation%domain(1), nRun, removals )

    ! what the gas gave the mass channels over this block, to ICE and to IGLOO's births
    if ( lawsOn ) call Law_After_MOSE( MOSE_simulation%domain(1), ICE_simulation, IGLOO )

    ! the mass IGLOO's materials generated over this block, which the gas did not get, to ICE
    if ( genIGOn ) call IGLOO_Gen_Deliver( MOSE_simulation%domain(1), ICE_simulation%domain(1), IGLOO, &
                                           IGLOO_src%ready .and. .not. IGLOO_src%eulerian, gen )

    call Report_Block_End( MOSE_simulation%domain(1), ICE_simulation, IGLOO, IGLOO_src, ICE_src, n_cycle, n_couple, &
                           removals, gen )

  end subroutine Advance_MOSE


  !> Source-term injection point, called by MOSE once per Runge-Kutta stage with the current domain, inside its
  !  parallel region (orphaned !$OMP DO only): the sources in force of each condensed solver go into MOSE's residual,
  !  on the level MOSE steps. A level below it, a coarse level of MOSE's multigrid cycle, receives them in the residual
  !  MOSE restricts to it.
  subroutine MOSE_external_routine(MOSE_domain)
    implicit none
    type(MOSE_domain_type), intent(inout) :: MOSE_domain

    if ( MOSE_domain%mg_level /= MOSE_obj_multigrid%MG_level ) return

    if ( IGLOO_src%ready ) then
      call IGLOOxMOSE( MOSE_domain, IGLOO, IGLOO_src%eulerian, i_MOSE, hydra_obj_sim_param%MOSE_iter(n_cycle), &
                       merge(hydra_MI2_obj%relCoeff(n_cycle), 1._R8, hydra_MI2_obj%relaxation) )
    endif

    ! MOSE_domain is the callback's argument, not the module-level simulation
    if ( ICE_src%ready ) call ICExMOSE( MOSE_domain, ICE_simulation%domain(1) )

    ! the mass channels of [MI2-Channels]: the gas keeps their books
    if ( lawsOn ) call LawxMOSE( MOSE_domain )

  end subroutine MOSE_external_routine


  !> A common output's MOSE solution, after MOSE's iterations: written as MOSE writes an output of its own on its finest
  !  grid, unless that state is on disk already, its end-of-run output follows, or MOSE steps a coarse level; then
  !  noted, with IGLOO's under-relaxation store when it is the field a restart reads. A time-accurate IGLOO's population
  !  follows IGLOO's outputs of the step: the caller saves it.
  subroutine MOSE_Step_Output()
    implicit none

    if ( MOSE_ended .or. MOSE_obj_multigrid%MG_level /= 1 .or. Output_Current('MOSE') ) return
    call Write_MOSE_Output( MOSE_simulation )
    call Note_Outputs()
    if ( hydra_MI2_obj%run_IGLOO ) call Save_Relaxation_If_Field_Current()

  end subroutine MOSE_Step_Output


  !> A common output's ICE solution, after ICE's iterations (ICE runs on one level): as MOSE_Step_Output.
  subroutine ICE_Step_Output()
    implicit none

    if ( ICE_ended .or. Output_Current('ICE') ) return
    call Write_ICE_Output( ICE_simulation )
    call Note_Outputs()

  end subroutine ICE_Step_Output


  !> IGLOO's part of a coupling step: one sweep on the gas state MOSE has just reached, in the coupling mode of the
  !  cycle. Nothing when IGLOO-coupling = none: its sources stay frozen.
  subroutine Advance_IGLOO()
    implicit none
    logical :: eulerian, cycleEnd, sweepWrites

    if ( hydra_MI2_obj%IGLOO_coupling(n_cycle) == IGLOO_NONE ) return

    call Set_IGLOO_Switches( IGLOO, n_cycle, eulerian )

    ! reset_state drops the sources MOSE has just consumed: mandatory before every sweep but the first, which
    ! IGLOO%setup prepared
    if ( IGLOO_src%ready ) call IGLOO%reset_state()

    ! the gas state in, then the solve; before MOSE's first iteration of the run its boundary records (the inflow mass
    ! flow) are not computed yet
    call Evaluate_Gas_Once( MOSE_simulation%domain(1) )
    call MOSExIGLOO( MOSE_simulation%domain(1), IGLOO )
    call Report_Inlet( mdotHanded, nHanded )
    ! IGLOO writes at a common output, at the end of its cycle, and before a re-read of input.ini (which may switch it
    ! off); the run's last sweep is untagged
    cycleEnd    = n_couple >= hydra_obj_sim_param%N_Coupling(n_cycle)
    sweptLast   = cycleEnd .and. all( hydra_MI2_obj%IGLOO_coupling(n_cycle+1:) == IGLOO_NONE )
    sweepWrites = commonOut .or. cycleEnd .or. Reread_At( n_couple + 1 )
    lastTag     = IGLOO_Output_Tag( sweptLast, MOSE_stepOut, n_step )
    call IGLOO%set_output( sweepWrites, lastTag )
    call IGLOO%solve()
    sweepStep  = n_step
    sweepWrote = sweepWrites
    if ( sweepWrites ) then
      wroteStep = n_step
      wroteTag  = lastTag
    endif

    ! IGLOO%source / %euler are valid from here until the next reset_state
    IGLOO_src = source_state_t( ready=.true., eulerian=eulerian, cycle=n_cycle, step=n_couple )

    ! refuse a non-finite value before MOSE applies it: the source-mode rates, or the Eulerian fields
    call Check_IGLOO_Sources( MOSE_simulation%domain(1), IGLOO, eulerian )

    ! a writing sweep's grid files: the source and Eulerian fields, valid until the next reset_state
    if ( sweepWrites ) call IGLOO%writeout()

  end subroutine Advance_IGLOO


  !> ICE's part of a coupling step: ICE-iter iterations on the gas state MOSE has just reached (ICE computes its
  !  sources from gas_phase internally); then, whether or not ICE iterated, the checks of what it hands the gas and
  !  its hand-off when both fields on disk are of this step.
  subroutine Advance_ICE()
    implicit none
    real(R8) :: t_ice0
    integer  :: i_ICE, itermaxKept
    logical  :: lastIter

    if ( hydra_MI2_obj%ICE_iter(n_cycle) /= 0 ) call MOSExICE( MOSE_simulation%domain(1), ICE_simulation%domain(1) )

    t_ice0 = ICE_simulation%domain(1)%time
    if ( ICE_ended .and. hydra_MI2_obj%ICE_iter(n_cycle) > 0 ) call Resumed( 'ICE', ICE_ended )
    ICE_obj_sim_param%TODO = 1
    do i_ICE = 1, hydra_MI2_obj%ICE_iter(n_cycle)
      if ( ICE_obj_sim_param%TODO > 2 ) exit
      ! the run's last ICE iteration ends on ICE's own iteration limit, as MOSE's
      lastIter = Last_Of_Run( hydra_MI2_obj%ICE_iter, i_ICE )
      if ( lastIter ) then
        itermaxKept = ICE_simulation%domain(1)%itermax
        ICE_simulation%domain(1)%itermax = ICE_obj_sim_param%iter_from_call + 1
      endif
      call ICE%solve( ICE_simulation, Dummy_Function )
      if ( lastIter ) then
        ICE_simulation%domain(1)%itermax = itermaxKept
        ICE_ended = .true.
      endif
      ! what this iteration removed, and the time it was made over (steady), or the block's mean source (time-accurate)
      call After_ICE_Step( ICE_simulation%domain(1) )
      if ( ICE_obj_sim_param%TODO <= 2 ) call ICE%postprocess( ICE_simulation )
      call Note_Outputs()
      ! after a solve with twcoupled set, cond_phase%source holds the rates of ICE's step
      ICE_src = source_state_t( ready=.true., cycle=n_cycle, step=n_couple )
    enddo

    ! a common output: ICE's solution of the step's end, the state its own output would have written
    if ( commonOut ) call ICE_Step_Output()

    call ICE_Block_Mean( ICE_simulation%domain(1) )
    ! the ICE time the generated mass's rates were integrated over
    if ( handRates .and. hydra_MI2_obj%ICE_iter(n_cycle) /= 0 ) &
      call Report_Values( 'ice-time', [t_ice0, ICE_simulation%domain(1)%time] )

    ! refuse a mass source of a material without a record, and a non-finite source, before MOSE applies them
    if ( ICE_src%ready ) call Check_ICE_Sources( MOSE_simulation%domain(1), ICE_simulation%domain(1) )

    call Save_Handoff_If_Fields_Current( ICE_simulation, ICE_src%ready )

  end subroutine Advance_ICE


  !> A coupling step of a cycle that advances MOSE together in physical time with ICE, with a time-accurate IGLOO, or
  !  with both: the time step they take, the condensed solvers' step on the gas at its start, then MOSE's with what that
  !  step gave it (stage by stage with IGLOO, and with ICE under the same RK2 or RK3); the clocks then agree. Each
  !  solver's output comes after the step.
  !  timeEnded: the run has reached its end time, or a solver its own stop condition; the step's output is then the
  !  end-of-run one.
  subroutine Advance_Together()
    implicit none
    type(removals_t) :: removals
    type(gen_t)      :: gen
    type(handed_t)   :: iglooStep
    character(len=:), allocatable :: group
    logical :: atEnd, lastMOSE, lastICE, withICE, withIGLOO
    integer :: it0, num0
    real(R8) :: t0

    withICE   = ICE_Shares( n_cycle )
    withIGLOO = IGLOO_Shares( n_cycle )
    group     = Step_Group( n_cycle )
    if ( withICE ) call Align_Clocks( MOSE_simulation%domain(1), ICE_simulation%domain(1), n_cycle )
    if ( withIGLOO ) call Align_IGLOO_Clock( MOSE_simulation%domain(1), IGLOO, n_cycle )
    it0  = MOSE_simulation%domain(1)%iter
    t0   = MOSE_simulation%domain(1)%time
    num0 = MOSE_obj_io%output_number
    ! the sources of a solver that does not iterate in this cycle stay in force
    call Report_Frozen_Sources( IGLOO_src, ICE_src, n_cycle, n_couple )
    call Report_Block_Start( MOSE_simulation%domain(1) )
    if ( withIGLOO ) call Report_Parcels( IGLOO, .true. )

    ! the gas at the start of the step, then the step; before MOSE's first iteration of the run its boundary records
    ! (the inflow mass flow MOSExIGLOO hands) are not computed yet
    if ( withICE ) call MOSExICE( MOSE_simulation%domain(1), ICE_simulation%domain(1) )
    if ( withIGLOO ) then
      call Evaluate_Gas_Once( MOSE_simulation%domain(1) )
      call MOSExIGLOO( MOSE_simulation%domain(1), IGLOO )
      call Report_Inlet( mdotHanded, nHanded )
    endif
    call Set_Shared_Step( MOSE_simulation%domain(1), ICE_simulation, IGLOO, n_cycle, hydra_obj_sim_param%time_threshold, &
                          atEnd )
    lastMOSE = atEnd .or. Last_Of_Run( hydra_obj_sim_param%MOSE_iter, 1 )
    lastICE  = .false.
    if ( withICE ) lastICE = atEnd .or. Last_Of_Run( hydra_MI2_obj%ICE_iter, 1 )

    if ( withIGLOO .or. Step_Stages(n_cycle) > 1 ) then
      call Advance_Stages( lastMOSE, lastICE, removals, iglooStep )
    else
      call Advance_Euler( lastMOSE, lastICE, removals )
    endif
    call Check_Step_Clocks( MOSE_simulation%domain(1), ICE_simulation, IGLOO, n_cycle )
    ! a step IGLOO shared: the books take what its stages handed, weighed as the update weighs them
    if ( withIGLOO ) then
      call Report_Block_End( MOSE_simulation%domain(1), ICE_simulation, IGLOO, IGLOO_src, ICE_src, n_cycle, n_couple, &
                             removals, gen, iglooStep )
      call Report_Parcels( IGLOO, .false. )
    else
      call Report_Block_End( MOSE_simulation%domain(1), ICE_simulation, IGLOO, IGLOO_src, ICE_src, n_cycle, n_couple, &
                             removals, gen )
    endif

    ! a solver that meets its own stop condition ends the run for both
    timeEnded = atEnd
    if ( MOSE_obj_sim_param%TODO > 2 .and. .not. lastMOSE ) call Stopped( 'MOSE', group )
    if ( withICE ) then
      if ( ICE_obj_sim_param%TODO  > 2 .and. .not. lastICE )  call Stopped( 'ICE', group )
    endif
    if ( timeEnded ) return

    if ( withICE ) then
      if ( ICE_obj_sim_param%TODO  <= 2 ) call ICE%postprocess( ICE_simulation )
    endif
    if ( MOSE_obj_sim_param%TODO <= 2 ) call MOSE%postprocess( MOSE_simulation )
    call Check_MOSE_Level1_Iter()
    call Note_Outputs()
    ! a common output of [HYDRA-IO] sol-diter, sol-dtime, after the solvers' own outputs of the step are noted; a
    ! cycle MOSE shares with IGLOO alone takes no ICE step, and its common output writes no ICE file
    if ( Hydra_Output_Due( it0, MOSE_simulation%domain(1)%iter, t0, MOSE_simulation%domain(1)%time ) ) then
      call MOSE_Step_Output()
      if ( withICE ) call ICE_Step_Output()
      ! a time-accurate IGLOO, sharing the step or frozen, under MOSE's number of this step; none at the schedule's last step
      if ( .not. MOSE_ended ) call TA_IGLOO_Output( IGLOO_Output_Tag( .false., &
        MOSE_obj_io%output_number /= num0 .and. Output_Current('MOSE'), n_step ), .false. )
    endif
    if ( hydra_MI2_obj%run_ICE ) call Save_Handoff_If_Fields_Current( ICE_simulation, ICE_src%ready )
    ! the population follows every write of MOSE's restart field, whatever [HYDRA-IO] sol-diter says, in a cycle IGLOO
    ! shares and in one it does not (a time-accurate IGLOO frozen)
    ! after IGLOO's outputs of the step: it holds the wall window they leave open
    if ( hydra_MI2_obj%run_IGLOO ) call Save_Population_If_Field_Current( IGLOO )

  end subroutine Advance_Together


  !> A time-accurate IGLOO's outputs (source, parcels in flight, wall window) under tag, once its parcels have a time:
  !  at the end of the run (last), at a common output of a step it shares, and of a cycle it sits out (FROZEN_WRITES).
  subroutine TA_IGLOO_Output ( tag, last )
    implicit none
    character(len=*), intent(in) :: tag
    logical,          intent(in) :: last

    if ( .not. (hydra_MI2_obj%run_IGLOO .and. iglooClock) ) return
    if ( .not. last ) then
      if ( .not. (IGLOO_Shares( n_cycle ) .or. FROZEN_WRITES) ) return
    endif
    call IGLOO%set_output( .true., tag )
    call IGLOO%writeout()

  end subroutine TA_IGLOO_Output


  !> The shared step with euler: ICE's step, then MOSE's with what ICE's gave it.
  subroutine Advance_Euler( lastMOSE, lastICE, removals )
    implicit none
    logical,          intent(in)    :: lastMOSE, lastICE
    type(removals_t), intent(inout) :: removals
    logical :: rebuilt
    integer :: itermaxMOSE, itermaxICE

    ! ICE, and what it gives the gas over the step
    if ( ICE_ended ) call Resumed( 'ICE', ICE_ended )
    ICE_obj_sim_param%TODO = 1
    itermaxICE = ICE_simulation%domain(1)%itermax
    if ( lastICE ) ICE_simulation%domain(1)%itermax = ICE_obj_sim_param%iter_from_call + 1
    call ICE%solve( ICE_simulation, Dummy_Function )
    ICE_simulation%domain(1)%itermax = itermaxICE
    ICE_ended = lastICE
    call After_ICE_Step( ICE_simulation%domain(1) )
    call ICE_Block_Mean( ICE_simulation%domain(1) )
    ICE_src = source_state_t( ready=.true., cycle=n_cycle, step=n_couple )
    call Check_ICE_Sources( MOSE_simulation%domain(1), ICE_simulation%domain(1) )

    ! MOSE over the same step, which it does not compute
    if ( MOSE_ended ) call Resumed( 'MOSE', MOSE_ended )
    call Open_Removals( MOSE_simulation%domain(1), ICE_src%ready, 1, removals )
    MOSE_obj_sim_param%TODO = 1
    i_MOSE = 1
    itermaxMOSE = MOSE_simulation%domain(1)%itermax
    if ( lastMOSE ) MOSE_simulation%domain(1)%itermax = MOSE_obj_sim_param%iter_from_call + 1
    call Before_MOSE_Iteration( MOSE_simulation, IGLOO, ICE_simulation, IGLOO_src, ICE_src, lawsOn, rebuilt )
    MOSE_obj_sim_param%HYDRA_time_accurate = .true.
    call MOSE%solve( MOSE_simulation, MOSE_external_routine )
    MOSE_obj_sim_param%HYDRA_time_accurate = .false.
    call Check_Shortage()
    MOSE_simulation%domain(1)%itermax = itermaxMOSE
    MOSE_ended = lastMOSE
    call Close_Removals( MOSE_simulation%domain(1), 1, removals )

  end subroutine Advance_Euler


  !> The shared step stage by stage (hydraMI2_Shared_Step): with ICE under the same RK2 or RK3, with a time-accurate
  !  IGLOO at MOSE's stages (1, 2 or 3), or with both at MOSE's stages. At each stage the condensed solvers receive the
  !  gas of the stage's state and take their stages, then MOSE takes its own with their exchanges. The drops that burn
  !  out leave after ICE's last stage, and the gas receives them in its last; IGLOO's parcels meet the boundaries after
  !  its last stage. ICE's stored removals reach the gas in the last stage whichever solver shares the step. iglooStep:
  !  what IGLOO's stages handed the gas, weighed as the update weighs them (Stage_Weight).
  subroutine Advance_Stages( lastMOSE, lastICE, removals, iglooStep )
    use MOSE_Mod_Explicit,     only: MOSE_Begin => Shared_Step_Begin, MOSE_Stage => Shared_Step_Stage, &
                                     MOSE_End => Shared_Step_End
    use ICE_Mod_Explicit,      only: ICE_Begin => Shared_Step_Begin, ICE_Stage => Shared_Step_Stage, &
                                     ICE_Events => Shared_Step_Events, ICE_End => Shared_Step_End
    use ICE_Mod_GhostExchange, only: select_ghost_level
    use ICE_Mod_Timers,        only: ICE_timer_iter_begin => timer_iter_begin, ICE_timer_iter_end => timer_iter_end
    use IGLOO_Mod_Step,        only: IGLOO_Begin => Shared_Step_Begin, IGLOO_Stage => Shared_Step_Stage, &
                                     IGLOO_Events => Shared_Step_Events, IGLOO_End => Shared_Step_End
    implicit none
    logical,          intent(in)    :: lastMOSE, lastICE
    type(removals_t), intent(inout) :: removals
    type(handed_t),   intent(out)   :: iglooStep
    logical  :: rebuilt, withICE, withIGLOO
    integer  :: itermaxMOSE, itermaxICE, k, n
    real(R8) :: w

    withICE   = ICE_Shares( n_cycle )
    withIGLOO = IGLOO_Shares( n_cycle )
    if ( lawsOn ) then
      if ( withICE .and. .not. withIGLOO ) then
        write(*,'(A)') ' [ERROR] MI2: MOSE and ICE advance together stage by stage (time-scheme RK2 or RK3), and '// &
          '[MI2-Channels] hands the gas amounts between solver steps: the two are not supported together. Use '// &
          'time-scheme = euler'
      elseif ( withICE ) then
        write(*,'(A)') ' [ERROR] MI2: MOSE, ICE and a time-accurate IGLOO advance together stage by stage, and '// &
          '[MI2-Channels] hands the gas amounts between solver steps: the two are not supported together'
      else
        write(*,'(A)') ' [ERROR] MI2: MOSE and a time-accurate IGLOO advance together stage by stage, and '// &
          '[MI2-Channels] hands the gas amounts between solver steps: the two are not supported together'
      endif
      call MI2_Stop_All ()
    endif
    n = Step_Stages( n_cycle )
    w = Last_Stage_Weight( n )

    if ( withICE ) then
      if ( ICE_ended )  call Resumed( 'ICE', ICE_ended )
    endif
    if ( MOSE_ended ) call Resumed( 'MOSE', MOSE_ended )
    if ( withICE ) ICE_obj_sim_param%TODO  = 1
    MOSE_obj_sim_param%TODO = 1
    i_MOSE = 1
    if ( withICE ) itermaxICE  = ICE_simulation%domain(1)%itermax
    itermaxMOSE = MOSE_simulation%domain(1)%itermax
    if ( lastICE )  ICE_simulation%domain(1)%itermax  = ICE_obj_sim_param%iter_from_call + 1
    if ( lastMOSE ) MOSE_simulation%domain(1)%itermax = MOSE_obj_sim_param%iter_from_call + 1
    call Before_MOSE_Iteration( MOSE_simulation, IGLOO, ICE_simulation, IGLOO_src, ICE_src, lawsOn, rebuilt )
    MOSE_obj_sim_param%HYDRA_time_accurate = .true.

    if ( withICE ) then
      call ICE_timer_iter_begin()
      call select_ghost_level( 1 )
      call ICE_Begin( ICE_simulation%domain(1) )
    endif
    if ( withIGLOO ) call IGLOO_Begin( IGLOO, n )
    call MOSE_Begin( MOSE_simulation%domain )

    do k = 1, n
      ! the gas of the stage's state (that of the step's start, for the first, ICE or IGLOO has: Advance_Together)
      if ( k > 1 ) then
        if ( withICE )   call MOSExICE( MOSE_simulation%domain(1), ICE_simulation%domain(1) )
        if ( withIGLOO ) call MOSExIGLOO( MOSE_simulation%domain(1), IGLOO )
      endif
      if ( withICE ) call ICE_Stage( ICE_simulation%domain(1), k )
      if ( withIGLOO ) then
        call IGLOO_Stage( IGLOO, k )
        ! refuse a non-finite rate before MOSE's stage applies it
        call Check_IGLOO_Sources( MOSE_simulation%domain(1), IGLOO, .false. )
        call Add_Handed( iglooStep, IGLOO_Handed( MOSE_simulation%domain(1), IGLOO ), Stage_Weight( n, k ) )
      endif
      if ( k == n ) then
        if ( withICE ) then
          ! the burn-out and births of ICE's step; its removals reach the gas in this stage, weighed w by the update
          call ICE_Events( ICE_simulation%domain(1) )
          call Take_ICE_Removals( ICE_simulation%domain(1) )
        endif
        ! IGLOO's parcels over the step: the boundaries they meet, their exits
        if ( withIGLOO ) call IGLOO_Events( IGLOO )
        ! ICE's stored removals: of this step, or of ICE's last step in an earlier cycle
        if ( hydra_MI2_obj%run_ICE ) &
          call Open_Removals( MOSE_simulation%domain(1), withICE .or. ICE_src%ready, 1, removals, w )
      endif
      if ( withICE )   ICE_src   = source_state_t( ready=.true., cycle=n_cycle, step=n_couple )
      if ( withIGLOO ) IGLOO_src = source_state_t( ready=.true., cycle=n_cycle, step=n_couple )
      call MOSE_Stage( MOSE_simulation%domain, k, MOSE_external_routine )
    enddo
    if ( hydra_MI2_obj%run_ICE ) call Close_Removals( MOSE_simulation%domain(1), 1, removals, w )

    if ( withICE ) then
      call ICE_End( ICE_simulation%domain(1) )
      call ICE_timer_iter_end()
    endif
    if ( withIGLOO ) call IGLOO_End( IGLOO )
    call MOSE_End( MOSE_simulation%domain )
    MOSE_obj_sim_param%HYDRA_time_accurate = .false.
    if ( withICE ) ICE_simulation%domain(1)%itermax  = itermaxICE
    MOSE_simulation%domain(1)%itermax = itermaxMOSE
    if ( withICE ) ICE_ended  = lastICE
    MOSE_ended = lastMOSE

    ! the step's rates, as after a step of euler
    if ( withICE ) then
      call Add_ICE_Means( ICE_simulation%domain(1) )
      call ICE_Block_Mean( ICE_simulation%domain(1) )
      call Check_ICE_Sources( MOSE_simulation%domain(1), ICE_simulation%domain(1) )
    endif
    call Check_Shortage()

  end subroutine Advance_Stages


  !> A solver's own stop condition, met in a step the solvers of group take together, ends the run.
  subroutine Stopped ( solver, group )
    implicit none
    character(len=*), intent(in) :: solver, group

    write(*,'(A)') ' [MI2] '//solver//' has met its own stop condition ([' //solver//'-Parameters] iter-threshold '// &
      'or time-threshold), which ends the run: '//group//' advance together'
    timeEnded = .true.

  end subroutine Stopped


  !> Each solver's end-of-run output (TODO = 3): its last iteration's rows and the solution due there, written once,
  !  then its final solution; ICE's hand-off; the books closed. A steady IGLOO wrote its files at its writing sweeps.
  subroutine Final_Postprocess()
    implicit none

    call Print_Marker( 'End of run: final output' )
    ! a run that ends on a coarse level writes the finest grid filled from it
    call Fill_Finest_Grid( MOSE_simulation )
    ! a restarted solver that made no iteration: its end-of-run output is the one it restarted from, not written again
    MOSE_obj_sim_param%TODO = 3
    if ( Made_No_Iteration('MOSE') ) then
      write(*,'(A)') ' [MI2] MOSE made no iteration in this run: its end-of-run output is the one it restarted from'
    else
      call MOSE%postprocess( MOSE_simulation )
    endif
    if ( hydra_MI2_obj%run_IGLOO ) call Write_Relaxation()
    ! a time-accurate IGLOO's last outputs, untagged, then its parcels with the gas field MOSE has just written
    if ( hydra_MI2_obj%run_IGLOO .and. .not. Made_No_Iteration('MOSE') ) then
      call TA_IGLOO_Output( IGLOO_Output_Tag( .true., .false., n_step ), .true. )
      call Write_Population( IGLOO )
    endif
    if ( hydra_MI2_obj%run_ICE ) then
      ICE_obj_sim_param%TODO = 3
      if ( Made_No_Iteration('ICE') ) then
        write(*,'(A)') ' [MI2] ICE made no iteration in this run: its end-of-run output is the one it restarted from'
      else
        call ICE%postprocess( ICE_simulation )
      endif
      call Write_ICE_Exchange( ICE_simulation, ICE_src%ready, MOSE_obj_sim_param%iter_general )
    endif
    ! IGLOO's last sweep is not on disk, or carries a non-last tag, when the sweeps after it were not made (input.ini
    ! read again, or the run ended before them)
    if ( sweepStep > 0 ) call Last_Sweep_Notice()
    ! every file written: no temporary file of the coupler's or of IGLOO's stays
    call Clean_Coupler_Files()
    if ( hydra_MI2_obj%run_IGLOO ) call IGLOO%clean_outputs()

    call Report_End( MOSE_simulation%domain(1) )

  end subroutine Final_Postprocess


  !> IGLOO's last sweep was not the schedule's last when it was made: the sweeps that were to follow it were not made
  !  (input.ini, read again, removed them, or the run ended before them: an end time or a solver's stop in a shared
  !  cycle), so its files carry the tag of a sweep that is not the last. A last sweep that wrote no file is not on disk:
  !  the notice names the files that are, those of the last sweep that wrote, whatever sol-overwrite says (a guard: the
  !  sweep before a re-read of input.ini writes, so a re-read that switches IGLOO off finds its last sweep on disk).
  subroutine Last_Sweep_Notice ()
    implicit none
    character(len=12) :: a, b
    character(len=:), allocatable :: onDisk

    if ( sweepWrote ) then
      if ( sweptLast .or. lastTag == '' ) return
      write(*,'(A)') ' [MI2] IGLOO''s files of its last sweep carry the tag "'//lastTag//'": the sweeps that were '// &
        'to follow it were not made (input.ini, read again, removed them, or the run ended before them)'
      return
    endif
    write(a,'(I0)') sweepStep
    if ( wroteStep == 0 ) then
      onDisk = 'IGLOO wrote no file in this run'
    else
      write(b,'(I0)') wroteStep
      if ( wroteTag == '' ) then
        onDisk = 'IGLOO''s files on disk are those of coupling step '//trim(b)//', untagged'
      else
        onDisk = 'IGLOO''s files on disk are those of coupling step '//trim(b)//', tag "'//wroteTag//'"'
      endif
    endif
    write(*,'(A)') ' [MI2] IGLOO''s last sweep (coupling step '//trim(a)//') is not on disk: it wrote no file, and '// &
      'input.ini, read again, set IGLOO-coupling = none before the sweep that would have written. '//onDisk

  end subroutine Last_Sweep_Notice


  !> Whether IGLOO makes a sweep in the current coupling step (a run without IGLOO has no list of cycles).
  logical function IGLOO_Sweeps ()
    implicit none

    IGLOO_Sweeps = .false.
    if ( hydra_MI2_obj%run_IGLOO ) IGLOO_Sweeps = hydra_MI2_obj%IGLOO_coupling(n_cycle) /= IGLOO_NONE

  end function IGLOO_Sweeps


  !> Whether iteration i of the current coupling step is the solver's last of the run: the step ends its cycle, i is
  !  the cycle's X-iter and no later cycle advances the solver (the schedule as last read).
  logical function Last_Of_Run ( Xiter, i )
    implicit none
    integer, intent(in) :: Xiter(:), i

    Last_Of_Run = n_couple >= hydra_obj_sim_param%N_Coupling(n_cycle) .and. i == Xiter(n_cycle) .and. &
                  all( Xiter(n_cycle+1:) <= 0 )

  end function Last_Of_Run


  !> A re-read of input.ini that advances a solver after the iteration the schedule had made its last: the run goes on,
  !  that iteration's rows and due solution were not written.
  subroutine Resumed ( solver, ended )
    implicit none
    character(len=*), intent(in)    :: solver
    logical,          intent(inout) :: ended

    write(*,'(A)') ' [WARNING] MI2: input.ini, read again, advances '//solver//' after the iteration the schedule had '// &
      'made its last: the rows and the solution due at that iteration were not written'
    ended = .false.

  end subroutine Resumed


  !> ICE accepts an external routine but never calls it; this satisfies the argument list.
  subroutine Dummy_Function
  end subroutine Dummy_Function

end program hydra_MI2_program
