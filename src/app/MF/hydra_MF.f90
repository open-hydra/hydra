program hydra_program
  use iso_fortran_env, only: I4 => int32, R8 => real64
#if defined (_OPENMP)
  use omp_lib
#endif
  use hydra_Parameters_m
  use hydra_Read_Ini,                only: Read_Inifile, Read_Inifile_Runtime
  use hydra_Config_Types_m
  use hydraMF_Mod_Import,            only: Assign_Phases
  use hydraMF_IO_Wall
  use hydraMF_Lib_Metrics,           only: Setup_Interface_Metric
  use hydraMF_Lib_Ghost,             only: Fill_Coupled_Ghost_Cell
  use hydraMF_Lib_Coupling_Segments, only: Setup_Coupling_Segments
  use hydraMF_Mod_dt,                only: Fix_Global_dt
  use hydraMF_Mod_BC_Coupled_Fluxes, only: BC_Coupled_Fluxes
  use hydraMF_Lib_Ablation,          only: Setup_Ablation_Coupling, Ablation_To_FUSS, Ablation_To_MOSE, &
                                           Report_Ablation_Coupling, Ablation_Dump_Step, Ablation_Write_Dump
  use hydraMF_Mod_Stages,            only: Stages_Shared, Check_Shared_Stages, Advance_Stages
  use hydraMF_Mod_FAS,               only: FAS_Setup_Flags, Cycle_Due, Coupled_Cycle
  use FUSS_Advanced_Types_m, only: FUSS_simulation_type
  use FUSS_Config_Types_m,   only: FUSS_obj_sim_param => obj_sim_param, FUSS_obj_multigrid => obj_multigrid
  use FUSS_Procedures_m,     only: FUSS_type
  use MOSE_Advanced_Types_m, only: MOSE_simulation_type
  use MOSE_Config_Types_m,   only: MOSE_obj_sim_param => obj_sim_param, MOSE_obj_multigrid => obj_multigrid
  use MOSE_Procedures_m,     only: MOSE_type
  use FUSS_Mod_MPI,          only: FUSS_mpi_init => mpi_init_env, FUSS_mpi_finalize => mpi_finalize_env, &
                                   mpi_is_root, mpi_size_
  use MOSE_Mod_MPI,          only: MOSE_mpi_init => mpi_init_env, MOSE_mpi_stop_all => mpi_stop_all
  use hydraMF_Mod_CouplingExchange, only: build_coupling_schedule, cleanup_coupling_schedule
  use hydra_Mod_Timers,      only: timer_run_begin, timer_summary, timer_report, &
                                   timer_step_begin, timer_step_end, &
                                   timer_fuss_begin, timer_fuss_end, &
                                   timer_fluid_begin, timer_fluid_end, &
                                   timer_coup_begin, timer_coup_end, &
                                   timer_fluid_name
#ifdef USE_MPI
  use FUSS_Mod_GhostExchange, only: FUSS_cleanup_ghost => cleanup_ghost_schedule
  use MOSE_Mod_GhostExchange, only: MOSE_cleanup_ghost => cleanup_ghost_schedule
#endif
  use IR_precision
  use hydra_Build_Stamp,     only: hydra_built
  use hydra_Mod_Print,       only: Print_Header, Execution_Text, Print_Section, Print_Group, Print_Item, Print_More, &
                                   Print_Close, Print_Marker, Print_Game_Over
  implicit none
  type(MOSE_type)            :: MOSE
  type(MOSE_simulation_type), target :: MOSE_simulation   ! TARGET: the probes of MOSE point at the state of their cells
  type(FUSS_type)            :: FUSS
  type(FUSS_simulation_type) :: FUSS_simulation
  ! Local
  integer :: nthreads
  character(len=clen_) :: extension
  character(len=hlen_) :: hydrafile
  integer  :: n_couple, n_wall, n, nmin, nmax
  integer  :: TODO, ex_FUSS_TODO, ex_MOSE_TODO
  integer  :: i_FUSS, i_MOSE, FUSS_iter, MOSE_iter
  integer  :: mgl, m, n_above
  real(R8) :: hydra_time, pp_time

  ! Initialize MPI (first call does MPI_INIT_THREAD; second just populates module state)
  call FUSS_mpi_init()
  call MOSE_mpi_init()

#if defined (_OPENMP)
  ! The size of the team: one thread writes it (every thread of the team writing it would be a data race)
  !$omp parallel
  !$omp single
  nthreads = OMP_GET_NUM_THREADS()
  !$omp end single
  !$omp end parallel
  FUSS_obj_sim_param%nthreads = nthreads
  MOSE_obj_sim_param%nthreads = nthreads
#else
  nthreads = 1
  FUSS_obj_sim_param%nthreads = 1
  MOSE_obj_sim_param%nthreads = 1
#endif

  if (mpi_is_root) call Print_Header( 'MF', 'conjugate heat transfer: MOSE (gas) + FUSS (solid)', hydra_built, &
                                      Execution_Text(nthreads, mpi_size_) )

  ! Populate hydra_objs
  call Read_Inifile ()

  ! Setup Time-Accurate
  hydra_time = 0.d0
  pp_time = 0.d0
  if ( hydra_obj_sim_param%time_accurate ) then
    FUSS_obj_sim_param%HYDRA_time_accurate = .true.
    MOSE_obj_sim_param%HYDRA_time_accurate = .true.
  endif

  ! Setup Multigrid
  if (hydra_obj_multigrid%MGL > 1) then
    FUSS_obj_sim_param%HYDRA_MG = .true.
    MOSE_obj_sim_param%HYDRA_MG = .true.
  endif
  ! Coupled FAS cycle ([HYDRA-Multigrid] cycle)
  call FAS_Setup_Flags()

  ! Setup Solvers
  call Assign_Phases()
  call FUSS%setup( FUSS_simulation )
  call MOSE%setup( MOSE_simulation )
  call Check_Shared_Stages()

  ! Coupling Initializations
  if (hydra_obj_io%coupling_wall) then
    allocate(IOwall(1:hydra_obj_multigrid%MGL))
    ! Metric of the coupled walls: no set-up, each side computes its half of the
    ! interface balance when needed (hydraMF_Lib_Metrics); report which metric it is
    call Setup_Interface_Metric()
    do m = 1, hydra_obj_multigrid%MGL
      if (index(hydra_obj_io%coupling_format,'ascii')>0) then
        extension = '.tec'
      else
        extension = '.szplt'
      endif

      ! The columns of the wall file on every rank (each sizes its share of the wall
      ! reduction by them), the file's patches on root
      call Set_Wall_Columns( FUSS_simulation%domain(m) )
      if (mpi_is_root) call Initialize_Wall_File( FUSS_simulation%domain(m), MOSE_simulation%domain(m), extension, m )
      
      ! Build the cross-solver coupling schedule for this MG level BEFORE any
      ! setup routine that may iterate over type(103) BCs. The schedule builds
      ! the partner_of_* indices even in serial.
      call build_coupling_schedule( FUSS_simulation%domain(m), MOSE_simulation%domain(m), m )
      ! Type 104 segments (collective under MPI: every rank builds the same list)
      call Setup_Coupling_Segments( FUSS_simulation%domain(m), MOSE_simulation%domain(m), m )
      call Fill_Coupled_Ghost_Cell( FUSS_simulation%domain(m), MOSE_simulation%domain(m), m )
    enddo
  endif

  ! Coupled ablating wall (FUSS 307, hydraMF_Lib_Ablation): nothing to do without one; with
  ! one, it refuses what cannot run (no coupling-wall, pyrolysis-gas or wall-file, a face with
  ! no MOSE 103 partner) and makes the MOSE partners blow. FUSS refuses multigrid on an
  ! ablating face, so the level is the only one.
  call Setup_Ablation_Coupling( FUSS_simulation%domain(hydra_obj_multigrid%MGL), &
                                MOSE_simulation%domain(hydra_obj_multigrid%MGL), hydra_obj_multigrid%MGL, &
                                stages = Stages_Shared() )

  ! Solve & Postprocess
  TODO = 1
  FUSS_obj_sim_param%TODO = TODO
  MOSE_obj_sim_param%TODO = TODO
  n_couple = 0
  n_wall = 0
  ! The running level: the coarsest of a new run, or the one both solvers restored from their restart. n_above: the
  ! steps of the coarser levels, not run, so that the level gets its whole level<m>-iter, as the solvers count it
  mgl = hydra_obj_multigrid%MGL
  n_above = 0
  if ( hydra_obj_multigrid%MGL > 1 ) then
    if ( MOSE_obj_multigrid%MG_level /= FUSS_obj_multigrid%MG_level ) &
      call MOSE_mpi_stop_all ( 'Restart: MOSE and FUSS start on different grid levels ('// &
                               trim(str(.true.,MOSE_obj_multigrid%MG_level))//' and '// &
                               trim(str(.true.,FUSS_obj_multigrid%MG_level))//'): restart both from solutions '// &
                               'of the same run, or both as new runs' )
    mgl = MOSE_obj_multigrid%MG_level
    if ( mgl < hydra_obj_multigrid%MGL ) n_above = sum(hydra_obj_multigrid%iter_threshold(mgl+1:))
  endif

  if (mpi_is_root) call Report_Coupling()

  ! Set-up is over: start the coupling clock
  timer_fluid_name = 'MOSE'
  call timer_run_begin()

  do while ( TODO <= 2 )

    call timer_step_begin()

    ! Set iteration number for each solver
    if ( hydra_obj_sim_param%time_accurate ) then
      FUSS_iter = 1
      MOSE_iter = 1
    elseif (hydra_obj_multigrid%MGL > 1) then
      FUSS_iter = hydra_obj_sim_param%FUSS_iter(1)
      MOSE_iter = hydra_obj_sim_param%MOSE_iter(1)
    else
      nmin = 0
      nmax = hydra_obj_sim_param%N_Coupling(1)
      FUSS_iter = hydra_obj_sim_param%FUSS_iter(1)
      MOSE_iter = hydra_obj_sim_param%MOSE_iter(1)
      if (size(hydra_obj_sim_param%N_Coupling) > 1) then 
        do n = 1, size(hydra_obj_sim_param%N_Coupling)
          if (n_couple >= nmin .and. n_couple < nmax ) then
            FUSS_iter = hydra_obj_sim_param%FUSS_iter(n)
            MOSE_iter = hydra_obj_sim_param%MOSE_iter(n)
          endif
          ! The last stage has no upper neighbour: reading N_Coupling(n+1) here would
          ! step one element past the end of the array.
          if (n == size(hydra_obj_sim_param%N_Coupling)) exit
          nmin = nmax
          nmax = hydra_obj_sim_param%N_Coupling(n+1)
        enddo
      endif
    endif

    ! Update hydra input.ini options
    if ( mod(n_couple+1, hydra_obj_io%ini_diter) == 0d0 ) then
      call Read_Inifile_Runtime()
      if ( hydra_obj_sim_param%time_accurate ) then
        FUSS_obj_sim_param%HYDRA_time_accurate = .true.
        MOSE_obj_sim_param%HYDRA_time_accurate = .true.
      else
        FUSS_obj_sim_param%HYDRA_time_accurate = .false.
        MOSE_obj_sim_param%HYDRA_time_accurate = .false.
      endif
    endif

    ! Set Global dt for time-accurate
    if ( hydra_obj_sim_param%time_accurate ) then
      if ( hydra_obj_multigrid%MGL > 1 ) then
        ! Every rank reads the same input: they stop here together, with exit code 1
        call MOSE_mpi_stop_all ( 'Multi-Grid can not be used for time-accurate simulations for now' )
      else
        call Fix_Global_dt ( FUSS_simulation, MOSE_simulation, hydra_time )
      endif
    endif

    if ( Stages_Shared() ) then
      ! Time-accurate with RK2/RK3: the two advance together stage by stage (hydraMF_Mod_Stages). Each solver
      ! re-reads its own input: the schemes are checked at every step
      call Check_Shared_Stages()
      if ( FUSS_obj_sim_param%TODO <= 2 .and. MOSE_obj_sim_param%TODO <= 2 ) then
        call Advance_Stages ( FUSS_simulation, MOSE_simulation, hydra_obj_io%coupling_wall )
        if ( FUSS_obj_sim_param%TODO <= 2 ) call FUSS%postprocess( FUSS_simulation )
        if ( MOSE_obj_sim_param%TODO <= 2 ) call MOSE%postprocess( MOSE_simulation )
      endif
      FUSS_iter = 0
      MOSE_iter = 0
    endif

    ! Solve FUSS
    do i_FUSS = 1, FUSS_iter
      if ( FUSS_obj_sim_param%TODO <= 2 ) then
        if (hydra_obj_io%coupling_wall) then
          call timer_coup_begin()
          call BC_Coupled_Fluxes ( FUSS_simulation%domain(mgl), MOSE_simulation%domain(mgl), mgl )
          call Ablation_To_FUSS ( FUSS_simulation%domain(mgl), MOSE_simulation%domain(mgl), mgl )
          call timer_coup_end()
        endif
        call timer_fuss_begin()
        call FUSS%solve( FUSS_simulation, FUSS_Dummy_Function )
        if ( FUSS_obj_sim_param%TODO <= 2 ) call FUSS%postprocess( FUSS_simulation )
        call timer_fuss_end()
        call Ablation_Dump_Step ( FUSS_simulation%domain(mgl) )
      endif
    enddo

    ! Solve MOSE
    do i_MOSE = 1, MOSE_iter
      if ( MOSE_obj_sim_param%TODO <= 2 ) then
        if (hydra_obj_io%coupling_wall) then
          call timer_coup_begin()
          call BC_Coupled_Fluxes ( FUSS_simulation%domain(mgl), MOSE_simulation%domain(mgl), mgl )
          call Ablation_To_MOSE ( FUSS_simulation%domain(mgl), MOSE_simulation%domain(mgl), mgl )
          call timer_coup_end()
        endif
        call timer_fluid_begin()
        call MOSE%solve( MOSE_simulation, Dummy_Function )
        if ( MOSE_obj_sim_param%TODO <= 2 ) call MOSE%postprocess( MOSE_simulation )
        call timer_fluid_end()
      endif
    enddo

    ! Coupled FAS cycle on the levels below mgl (hydraMF_Mod_FAS)
    if ( Cycle_Due( MOSE_simulation, mgl ) ) &
      call Coupled_Cycle( FUSS_simulation, MOSE_simulation, mgl, hydra_obj_io%coupling_wall )
    
    n_couple = n_couple + 1
    call Report_Ablation_Coupling( FUSS_simulation%domain(mgl), MOSE_simulation%domain(mgl), mgl, n_couple, hydra_time )
    
    ! Intermediate Postprocess
    if (hydra_obj_multigrid%MGL > 1 .and. n_above + n_couple == sum(hydra_obj_multigrid%iter_threshold(mgl:))) then
      if (mpi_is_root) &
        call Print_Marker( 'Grid level done at coupling step '//trim(str(.true.,n_couple))//': output' )
      if (hydra_obj_io%coupling_wall) then
        n_wall = n_wall+1
        if (mgl == 1) then
          hydrafile = 'hydra-wall'
          if (.not.hydra_obj_io%coupling_overwrite) hydrafile = trim(hydrafile)//trim(str(.true.,n_wall))
        else
          hydrafile = 'hydra-wall-level'//trim(str(.true.,mgl))
        endif
        call Write_Wall_Solution( FUSS_simulation%domain(mgl), MOSE_simulation%domain(mgl), hydrafile, mgl )
      endif

      mgl = mgl - 1

    elseif ( mod(n_couple, hydra_obj_io%coupling_diter) == 0d0 .or. hydra_time >= pp_time + hydra_obj_io%coupling_dtime ) then
      if (mpi_is_root) call Print_Marker( Output_Text() )
      FUSS_obj_sim_param%HYDRA_postprocess = .true.
      MOSE_obj_sim_param%HYDRA_postprocess = .true.
      ex_FUSS_TODO = FUSS_obj_sim_param%TODO
      ex_MOSE_TODO = MOSE_obj_sim_param%TODO
      FUSS_obj_sim_param%TODO = 2
      MOSE_obj_sim_param%TODO = 2
      call FUSS%postprocess( FUSS_simulation )
      call MOSE%postprocess( MOSE_simulation )
      if (hydra_obj_io%coupling_wall) then
        n_wall = n_wall+1
        if (mgl == 1) then
          hydrafile = 'hydra-wall'
          if (.not.hydra_obj_io%coupling_overwrite) hydrafile = trim(hydrafile)//trim(str(.true.,n_wall))
        else
          hydrafile = 'hydra-wall-level'//trim(str(.true.,mgl))
        endif
        call Write_Wall_Solution( FUSS_simulation%domain(mgl), MOSE_simulation%domain(mgl), hydrafile, mgl )
      endif
      call Ablation_Write_Dump ()
      FUSS_obj_sim_param%TODO = ex_FUSS_TODO
      MOSE_obj_sim_param%TODO = ex_MOSE_TODO
      FUSS_obj_sim_param%HYDRA_postprocess = .false.
      MOSE_obj_sim_param%HYDRA_postprocess = .false.
      pp_time = hydra_time
    endif

    ! Check if Exit from loop
    if ( FUSS_obj_sim_param%TODO == 3 .and. MOSE_obj_sim_param%TODO == 3 ) then
      TODO = 3
    endif
    if ( n_couple == hydra_obj_sim_param%N_Coupling(size(hydra_obj_sim_param%N_Coupling)) ) then
      TODO = 3
      FUSS_obj_sim_param%TODO = 3
      MOSE_obj_sim_param%TODO = 3
    endif
    if ( hydra_obj_multigrid%MGL > 1 .and. mgl == 0 ) then
      TODO = 3
      FUSS_obj_sim_param%TODO = 3
      MOSE_obj_sim_param%TODO = 3
    endif
    if ( hydra_obj_sim_param%time_accurate .and. hydra_time >= hydra_obj_sim_param%time_threshold) then
      TODO = 3
      FUSS_obj_sim_param%TODO = 3
      MOSE_obj_sim_param%TODO = 3
    endif

    if ( TODO <= 2 ) then
      FUSS_obj_sim_param%TODO = 1
      MOSE_obj_sim_param%TODO = 1
    endif

    ! Wall-clock report (collective: every rank runs the same step counter)
    call timer_step_end()
    if ( hydra_obj_io%timer_diter > 0 ) then
      if ( mod (n_couple, hydra_obj_io%timer_diter) == 0 ) call timer_report ( n_couple )
    endif

  enddo

  ! Timing summary (collective - every rank contributes its accumulators)
  call timer_summary()

  if (mpi_is_root) call Print_Marker( 'End of run: final output' )
  call FUSS%postprocess( FUSS_simulation )
  call MOSE%postprocess( MOSE_simulation )
  if (hydra_obj_io%coupling_wall) then
    hydrafile='hydra-wall'
    call Write_Wall_Solution( FUSS_simulation%domain(1), MOSE_simulation%domain(1), hydrafile, 1 )
  endif
  call Ablation_Write_Dump ()

  ! Free persistent MPI requests before finalizing
  call cleanup_coupling_schedule()
#ifdef USE_MPI
  call FUSS_cleanup_ghost()
  call MOSE_cleanup_ghost()
#endif

  ! Finalize MPI environment
  call FUSS_mpi_finalize()

  if (mpi_is_root) call Print_Game_Over()

contains

  !> What the run couples, once both solvers are set up.
  subroutine Report_Coupling ()
    use FUSS_Config_Types_m, only: FUSS_time_scheme => obj_time_scheme
    use MOSE_Config_Types_m, only: MOSE_time_scheme => obj_time_scheme
    character(len=64) :: a

    call Print_Section( 'Coupling' )
    call Print_Group( 'Schedule', first=.true. )
    call Print_Item( 'Coupling steps', Ints(hydra_obj_sim_param%N_Coupling) )
    call Print_Item( 'Iterations per step', 'FUSS '//Ints(hydra_obj_sim_param%FUSS_iter)//', MOSE '// &
                     Ints(hydra_obj_sim_param%MOSE_iter) )
    if ( hydra_obj_multigrid%MGL > 1 ) call Print_Item( 'Grid levels', Ints([hydra_obj_multigrid%MGL]) )
    if ( hydra_obj_multigrid%MGL > 1 .and. mgl < hydra_obj_multigrid%MGL ) &
      call Print_Item( 'Starting level', Ints([mgl])//', restored with the restart' )
    if ( trim(hydra_obj_multigrid%cycle) /= 'none' ) &
      call Print_Item( 'Multigrid cycle', trim(hydra_obj_multigrid%cycle)//'-cycle of MOSE and FUSS together, pre '// &
                       Ints([hydra_obj_multigrid%pre_iter])//', post '//Ints([hydra_obj_multigrid%post_iter])// &
                       ', coarse '//Ints([hydra_obj_multigrid%coarse_iter]) )
    if ( hydra_obj_sim_param%time_accurate ) then
      if ( FUSS_time_scheme%n_RK > 1 .and. FUSS_time_scheme%n_RK == MOSE_time_scheme%n_RK ) then
        call Print_Item( 'Time', 'one step shared, stage by stage (RK'//Ints([FUSS_time_scheme%n_RK])//')' )
      else
        call Print_Item( 'Time', 'one step shared, first order' )
      endif
      if ( hydra_obj_sim_param%time_threshold < 1.e29_R8 ) then
        write(a,'(ES10.3)') hydra_obj_sim_param%time_threshold
        call Print_Item( 'End time', trim(adjustl(a))//' s' )
      endif
    else
      call Print_Item( 'Time', 'steady: pseudo-time' )
    endif
    call Print_Group( 'Output' )
    if ( hydra_obj_io%coupling_wall ) then
      call Print_Item( 'Coupled walls', 'hydra-wall'//trim(extension)//merge(' (overwritten)', '              ', &
                       hydra_obj_io%coupling_overwrite) )
    else
      call Print_Item( 'Coupled walls', 'not written' )
    endif
    call Print_Item( 'Every', Ints([hydra_obj_io%coupling_diter])//' coupling steps' )
    if ( hydra_obj_io%coupling_dtime < 1.e29_R8 ) then
      write(a,'(ES10.3)') hydra_obj_io%coupling_dtime
      call Print_More( 'and every '//trim(adjustl(a))//' s' )
    endif
    call Print_Close()

  end subroutine Report_Coupling


  !> The marker of an output during the run.
  function Output_Text () result( text )
    character(len=:), allocatable :: text
    character(len=32) :: a

    text = 'Output at coupling step '//Ints([n_couple])
    if ( hydra_obj_sim_param%time_accurate ) then
      write(a,'(ES12.5)') hydra_time
      text = text//', t = '//trim(adjustl(a))//' s'
    endif

  end function Output_Text


  !> Integers as text, separated by spaces.
  function Ints ( v ) result( text )
    integer, intent(in) :: v(:)
    character(len=:), allocatable :: text
    character(len=16) :: a
    integer :: i

    text = ''
    do i = 1, size(v)
      write(a,'(I0)') v(i)
      if (i > 1) text = text//' '
      text = text//trim(a)
    enddo

  end function Ints

  subroutine Dummy_Function

  end subroutine Dummy_Function

  ! FUSS calls its hook once per Runge-Kutta stage with the domain, through the checked
  ! interface FUSS_Hook_Interface_m::external_function_if; an argument-less dummy does not
  ! match it.
  subroutine FUSS_Dummy_Function ( domain )
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
  end subroutine FUSS_Dummy_Function

end program hydra_program