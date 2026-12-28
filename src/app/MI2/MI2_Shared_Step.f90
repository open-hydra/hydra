!> MOSE advanced together in physical time with ICE, with a time-accurate IGLOO, or with both: in a cycle that
!  runs them, all time-accurate, each coupling step is one time step that they take together.
!
!    1. ICE receives the gas at t
!    2. the step dt is the smaller of MOSE's and ICE's, and ICE's (next_step) is short enough for the gas to relax to
!       the drops, however heavy their load
!    3. ICE steps over dt
!    4. MOSE steps over the same dt, with what ICE's step gave it
!
!  So the gas receives exactly what the drops lost over the step: nothing lags, nothing is left at the end of the run.
!  With time-scheme = euler in both, the coupling is first order in time.
!
!  With RK2 or RK3 in both, the step is one of a partitioned Runge-Kutta scheme of that order (hydra_MI2,
!  Advance_Stages). Each stage
!
!    1. ICE receives the gas of the stage's state
!    2. ICE takes its stage: its exchange is evaluated at the stage's state of both
!    3. MOSE takes its stage with that exchange
!
!  and both combine their stages with the same Shu-Osher weights, so the gas receives what the drops lose at every
!  stage. The drops that burn out leave after ICE's last stage; the gas receives them in its last stage, at the rate
!  that stage's weight in the update turns into the whole amount (Last_Stage_Weight).
!
!  A time-accurate IGLOO ([IGLOO-Numerics] time-accurate, read through IGLOO_Mod_Step) takes the step stage by stage
!  at MOSE's stages, 1, 2 or 3 (it has no time scheme of its own): at each stage IGLOO receives the gas of the stage's
!  state and takes its stage, then MOSE takes its own with IGLOO's rates of that stage. Its parcels meet the
!  boundaries after its last stage.
!
!  ICE and a time-accurate IGLOO share the step with MOSE together when ICE's time-scheme is MOSE's: at each stage
!  both receive the same gas and take their stages, and MOSE takes its own with both exchanges; the step bounds the sum
!  of the two loads (Both_Step). A steady IGLOO iterating there is refused.
!
!  This module holds the rules of such a cycle and the step; the sequence is in hydra_MI2 (Advance_Together).
module hydraMI2_Shared_Step
  use hydraMI2_MPI, only: MI2_Stop_All, MI2_Abort, Global_Min
  use iso_fortran_env, only: R8 => real64

  implicit none
  private

  public :: Shares_Step, ICE_Shares, IGLOO_Shares, Set_IGLOO_Clock, Check_Shared_Cycles, Align_Clocks, Set_Shared_Step
  public :: Run_Time_Reached, Step_Stages, Last_Stage_Weight, Stage_Weight, Align_IGLOO_Clock, iglooClock, Step_Group
  public :: Check_Step_Clocks, Check_Clocks, iglooTA, FROZEN_WRITES

  !> The two clocks agree, and the end of the run is reached, to this part of the time.
  real(R8), parameter :: TOL_TIME = 1.e-12_R8

  character(len=*), parameter :: E_ = ' [ERROR] MI2: '

  !> IGLOO is time-accurate (Set_IGLOO_Clock, after IGLOO's setup).
  logical, protected :: iglooTA = .false.
  !> A time-accurate IGLOO writes its outputs at the common outputs of a cycle it sits out, too.
  logical, parameter :: FROZEN_WRITES = .true.
  !> A time-accurate IGLOO's parcels have a time: MOSE's, given at the first step IGLOO shares (Align_IGLOO_Clock), or
  !  that of the population a restart read back (Restore_Population); MOSE's time handed to IGLOO (set_time).
  logical :: iglooClock = .false., iglooTimeGiven = .false.

contains

  !> Cycle c advances MOSE together in physical time with ICE (ICE_Shares), or with IGLOO (IGLOO_Shares).
  logical function Shares_Step ( c )
    implicit none
    integer, intent(in) :: c

    Shares_Step = ICE_Shares( c ) .or. IGLOO_Shares( c )

  end function Shares_Step


  !> Cycle c advances MOSE and ICE together in physical time.
  logical function ICE_Shares ( c )
    use hydra_Config_Types_m,    only: hydra_obj_sim_param
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    use MOSE_Config_Types_m,     only: MOSE_time_scheme => obj_time_scheme
    use ICE_Config_Types_m,      only: ICE_time_scheme  => obj_time_scheme
    implicit none
    integer, intent(in) :: c

    ICE_Shares = .false.
    if ( .not. hydra_MI2_obj%run_ICE ) return
    if ( .not. (MOSE_time_scheme%time_accurate .and. ICE_time_scheme%time_accurate) ) return
    ICE_Shares = hydra_obj_sim_param%MOSE_iter(c) > 0 .and. hydra_MI2_obj%ICE_iter(c) > 0

  end function ICE_Shares


  !> Cycle c advances MOSE and a time-accurate IGLOO together in physical time: IGLOO-coupling = sources there.
  logical function IGLOO_Shares ( c )
    use hydra_Config_Types_m,    only: hydra_obj_sim_param
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj, IGLOO_SOURCES
    use MOSE_Config_Types_m,     only: MOSE_time_scheme => obj_time_scheme
    implicit none
    integer, intent(in) :: c

    IGLOO_Shares = .false.
    if ( .not. (hydra_MI2_obj%run_IGLOO .and. iglooTA) ) return
    if ( .not. MOSE_time_scheme%time_accurate ) return
    IGLOO_Shares = hydra_obj_sim_param%MOSE_iter(c) > 0 .and. hydra_MI2_obj%IGLOO_coupling(c) == IGLOO_SOURCES

  end function IGLOO_Shares


  !> After IGLOO's setup: whether IGLOO is time-accurate (IGLOO_Mod_Step's time_accurate; MI2 reads no IGLOO key).
  subroutine Set_IGLOO_Clock ( timeAccurate )
    implicit none
    logical, intent(in) :: timeAccurate

    iglooTA = timeAccurate

  end subroutine Set_IGLOO_Clock


  !> The stages a shared step of cycle c takes together: with IGLOO, MOSE's (IGLOO has no time scheme of its own; with
  !  ICE too, ICE's must be the same, Check_Three_Way); with ICE, those of the time-scheme MOSE and ICE share, 1 when
  !  theirs differ (each then takes its own stages in its step, and the coupling is first order).
  integer function Step_Stages ( c )
    use MOSE_Config_Types_m, only: MOSE_time_scheme => obj_time_scheme
    implicit none
    integer, intent(in) :: c

    Step_Stages = MOSE_time_scheme%n_RK
    if ( IGLOO_Shares( c ) ) return
    if ( MOSE_time_scheme%n_RK /= ICE_Stages() ) Step_Stages = 1

  end function Step_Stages


  !> The solvers that take the steps of cycle c together, as the messages name them.
  function Step_Group ( c ) result( group )
    implicit none
    integer, intent(in) :: c
    character(len=:), allocatable :: group

    if ( ICE_Shares( c ) .and. IGLOO_Shares( c ) ) then
      group = 'MOSE, ICE and IGLOO'
    elseif ( ICE_Shares( c ) ) then
      group = 'MOSE and ICE'
    else
      group = 'MOSE and IGLOO'
    endif

  end function Step_Group


  !> The solvers cycle c advances together in physical time, as the clock messages name them.
  function Cycle_Solvers ( c ) result( names )
    implicit none
    integer, intent(in) :: c
    character(len=:), allocatable :: names

    if ( ICE_Shares( c ) .and. IGLOO_Shares( c ) ) then
      names = 'MOSE, ICE and a time-accurate IGLOO'
    elseif ( ICE_Shares( c ) ) then
      names = 'MOSE and ICE'
    else
      names = 'MOSE and a time-accurate IGLOO'
    endif

  end function Cycle_Solvers


  !> A cycle MOSE, ICE and a time-accurate IGLOO share: ICE at MOSE's stages, and a step that bounds ICE's load. Before
  !  each step IGLOO shares too, after ICE's own re-read of input.ini.
  subroutine Check_Three_Way ( c )
    use MOSE_Config_Types_m,     only: MOSE_time_scheme => obj_time_scheme
    use ICE_Config_Types_m,      only: ICE_time_scheme  => obj_time_scheme
    implicit none
    integer, intent(in) :: c
    character(len=12) :: cyc

    if ( .not. IGLOO_Shares( c ) ) return
    if ( .not. ICE_Shares( c ) ) return
    write(cyc,'(I0)') c
    if ( ICE_Stages() /= MOSE_time_scheme%n_RK ) then
      write(*,'(A,I0,A,I0,A)') E_//'cycle '//trim(cyc)//' advances MOSE, ICE and a time-accurate IGLOO together '// &
        'stage by stage at MOSE''s ', MOSE_time_scheme%n_RK, ' stages, and ICE''s time-scheme has ', ICE_Stages(), &
        ': a step the three share with different time-schemes is not available. Set the same time-scheme in '// &
        '[MOSE-Numerics] and [ICE-Numerics]'
      call MI2_Stop_All ()
    endif
    if ( .not. ICE_time_scheme%tau_factor > 0._R8 ) then
      write(*,'(A)') E_//'cycle '//trim(cyc)//' advances MOSE, ICE and a time-accurate IGLOO together, and '// &
        '[ICE-Numerics] tau-factor = 0: ICE''s step then does not bound the relaxation of its drops, and the step of '// &
        'the three, which adds the two loads, is not available without it. Set tau-factor > 0 (1 by default)'
      call MI2_Stop_All ()
    endif

  end subroutine Check_Three_Way


  !> Cycle c iterates MOSE and ICE: the two on one clock. At set-up, at a re-read of input.ini, and before each step:
  !  ICE reads its own input.ini again during the run.
  subroutine Check_Clocks ( c )
    use hydra_Config_Types_m,    only: hydra_obj_sim_param
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    use MOSE_Config_Types_m,     only: MOSE_time_scheme => obj_time_scheme
    use ICE_Config_Types_m,      only: ICE_time_scheme  => obj_time_scheme
    implicit none
    integer, intent(in) :: c

    ! ICE_iter holds one entry without ICE
    if ( .not. hydra_MI2_obj%run_ICE ) return
    if ( hydra_obj_sim_param%MOSE_iter(c) <= 0 .or. hydra_MI2_obj%ICE_iter(c) <= 0 ) return
    if ( MOSE_time_scheme%time_accurate .neqv. ICE_time_scheme%time_accurate ) call Two_Clocks( c )

  end subroutine Check_Clocks


  !> Cycle c iterates MOSE and ICE, and only one of the two is time-accurate.
  subroutine Two_Clocks ( c )
    use MOSE_Config_Types_m, only: MOSE_time_scheme => obj_time_scheme
    implicit none
    integer, intent(in) :: c
    character(len=12) :: cyc

    write(cyc,'(I0)') c
    write(*,'(A)') E_//'cycle '//trim(cyc)//' advances MOSE and ICE together, and only '// &
      trim(merge('MOSE', 'ICE ', MOSE_time_scheme%time_accurate))//' is time-accurate: the two need the same '// &
      'clock. Set time-accurate to the same value in [MOSE-Numerics] and [ICE-Numerics], or advance them in '// &
      'separate cycles'
    call MI2_Stop_All ()

  end subroutine Two_Clocks


  !> The step of MOSE, ICE and IGLOO [s]: 1/dt = 1/(ICE's relaxation step) + 1/(IGLOO's offer), either alone if the
  !  other is none.
  real(R8) function Both_Step ( ICE_domain, iglooOffer )
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Config_Types_m,   only: ICE_time_scheme => obj_time_scheme
    use ICE_Mod_Sources,      only: gas_relaxation_step
    implicit none
    type(ICE_domain_type), intent(in) :: ICE_domain
    real(R8),              intent(in) :: iglooOffer
    real(R8) :: relax, cE

    ! ICE's constant in the step of the three: its tau-factor (each solver's own); r1 would hold IGLOO's for both
    cE = ICE_time_scheme%tau_factor
    relax = gas_relaxation_step( ICE_domain, cE )
    ! ICE's function looks at the blocks of this rank only: the least over the ranks
    call Global_Min( relax )
    if ( relax >= huge(1._R8) ) then
      Both_Step = iglooOffer
    elseif ( iglooOffer >= huge(1._R8) ) then
      Both_Step = relax
    else
      Both_Step = 1._R8/( 1._R8/relax + 1._R8/iglooOffer )
    endif

  end function Both_Step


  !> The weight the update of a step of n stages gives the residual of its last stage (Shu-Osher form: euler 1,
  !  RK2 1/2, RK3 2/3).
  pure real(R8) function Last_Stage_Weight ( n )
    implicit none
    integer, intent(in) :: n

    select case (n)
    case (2);     Last_Stage_Weight = 0.5_R8
    case (3);     Last_Stage_Weight = 2._R8/3._R8
    case default; Last_Stage_Weight = 1._R8
    end select

  end function Last_Stage_Weight


  !> The weight the update of a step of n stages gives the residual of its stage k: the product of the Shu-Osher
  !  coefficients of stages k to n (euler 1; RK2 1/2, 1/2; RK3 1/6, 1/6, 2/3). The step's mean of a rate is the sum of
  !  its stage values so weighed.
  pure real(R8) function Stage_Weight ( n, k )
    implicit none
    integer, intent(in) :: n, k
    real(R8), parameter :: C(3,3) = reshape([ 1._R8, 0._R8,   0._R8,        &
                                              1._R8, 0.5_R8,  0._R8,        &
                                              1._R8, 0.25_R8, 2._R8/3._R8 ], shape(C), order=[2,1])

    Stage_Weight = product( C(n, k:n) )

  end function Stage_Weight


  !> The stages of ICE's time-scheme.
  integer function ICE_Stages ()
    use ICE_Config_Types_m, only: ICE_time_scheme => obj_time_scheme
    implicit none

    select case (trim(ICE_time_scheme%solver_type))
    case ('RK2');  ICE_Stages = 2
    case ('RK3');  ICE_Stages = 3
    case default;  ICE_Stages = 1
    end select

  end function ICE_Stages


  !> After the solvers' setup and each re-read of the schedule: what a cycle that advances MOSE together in physical
  !  time with ICE, or with a time-accurate IGLOO (Check_IGLOO_Cycles), needs. Cycles first on: a finished cycle is not
  !  checked again.
  subroutine Check_Shared_Cycles ( first )
    use hydra_Config_Types_m,    only: hydra_obj_sim_param
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj, IGLOO_NONE
    use MOSE_Config_Types_m,     only: MOSE_time_scheme => obj_time_scheme, obj_chemistry, obj_multirate, &
                                       MOSE_multigrid => obj_multigrid
    use ICE_Config_Types_m,      only: ICE_time_scheme  => obj_time_scheme
    implicit none
    integer, intent(in) :: first   !> 1 at set-up, the running cycle at a re-read
    character(len=12) :: cyc
    integer :: c
    logical, save :: noted = .false.

    call Check_IGLOO_Cycles( first )
    if ( .not. hydra_MI2_obj%run_ICE ) return
    do c = first, size(hydra_obj_sim_param%MOSE_iter)
      if ( hydra_obj_sim_param%MOSE_iter(c) <= 0 .or. hydra_MI2_obj%ICE_iter(c) <= 0 ) cycle
      write(cyc,'(I0)') c
      call Check_Clocks( c )
      if ( .not. ICE_Shares(c) ) cycle
      if ( hydra_obj_sim_param%MOSE_iter(c) /= 1 .or. hydra_MI2_obj%ICE_iter(c) /= 1 ) then
        write(*,'(A)') E_//'cycle '//trim(cyc)//' advances MOSE and ICE together in physical time: a coupling step '// &
          'is one time step of both. Set MOSE-iter = 1 and ICE-iter = 1 there, and the number of steps in N-coupling'
        call MI2_Stop_All ()
      endif
      if ( hydra_MI2_obj%run_IGLOO ) then
        if ( hydra_MI2_obj%IGLOO_coupling(c) /= IGLOO_NONE .and. .not. IGLOO_Shares(c) ) then
          write(*,'(A)') E_//'cycle '//trim(cyc)//' advances MOSE and ICE together in physical time, and IGLOO '// &
            'iterates in it too: a step the three share is not available with a steady IGLOO ([IGLOO-Numerics] '// &
            'time-accurate = false). Set IGLOO-coupling = none there, make IGLOO time-accurate, or advance MOSE and '// &
            'ICE in separate cycles'
          call MI2_Stop_All ()
        endif
      endif
      call Check_Three_Way( c )
      if ( MOSE_time_scheme%n_RK /= ICE_Stages() .and. .not. noted ) then
        write(*,'(A)') ' [MI2] cycle '//trim(cyc)//' advances MOSE and ICE together in physical time with different '// &
          'time-schemes: each takes its own stages in the step, and the coupling is first order. The same RK2 or RK3 '// &
          'in [MOSE-Numerics] and [ICE-Numerics] couples them stage by stage, at the scheme''s order'
        noted = .true.
      endif
      if ( Step_Stages(c) > 1 ) then
        if ( obj_chemistry%N_strang /= 1 ) then
          write(*,'(A)') E_//'cycle '//trim(cyc)//' advances MOSE and ICE together stage by stage, and MOSE''s '// &
            'Strang splitting of the chemistry would split each stage. Use time-scheme = euler, or chemistry '// &
            'without Strang splitting'
          call MI2_Stop_All ()
        endif
        if ( obj_multirate%enabled .or. trim(MOSE_multigrid%cycle) /= 'none' ) then
          write(*,'(A)') E_//'cycle '//trim(cyc)//' advances MOSE and ICE together stage by stage: MOSE''s '// &
            'multirate stepping and multigrid cycles are not supported. Switch them off'
          call MI2_Stop_All ()
        endif
      endif
    enddo

  end subroutine Check_Shared_Cycles


  !> What a time-accurate IGLOO needs in each cycle in which it iterates: MOSE time-accurate (one clock), the source
  !  mode, one MOSE iteration per coupling step, and none of what a step taken stage by stage cannot carry. A cycle in
  !  which ICE shares the step too takes ICE's rules as well (Check_Shared_Cycles, Check_Three_Way). Cycles first on.
  subroutine Check_IGLOO_Cycles ( first )
    use hydra_Config_Types_m,    only: hydra_obj_sim_param
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj, IGLOO_NONE, IGLOO_SOURCES
    use MOSE_Config_Types_m,     only: MOSE_time_scheme => obj_time_scheme, obj_chemistry, obj_multirate, &
                                       MOSE_multigrid => obj_multigrid
    implicit none
    integer, intent(in) :: first
    character(len=12) :: cyc
    integer :: c

    if ( .not. (hydra_MI2_obj%run_IGLOO .and. iglooTA) ) return
    do c = first, size(hydra_obj_sim_param%MOSE_iter)
      if ( hydra_MI2_obj%IGLOO_coupling(c) == IGLOO_NONE ) cycle
      write(cyc,'(I0)') c
      if ( .not. MOSE_time_scheme%time_accurate ) then
        write(*,'(A)') E_//'cycle '//trim(cyc)//' advances a time-accurate IGLOO ([IGLOO-Numerics] time-accurate = '// &
          'true), and MOSE steps in pseudo-time: the two need the same clock. Set time-accurate to the same value in '// &
          '[MOSE-Numerics] and [IGLOO-Numerics]'
        call MI2_Stop_All ()
      endif
      if ( hydra_MI2_obj%IGLOO_coupling(c) /= IGLOO_SOURCES ) then
        write(*,'(A)') E_//'cycle '//trim(cyc)//' advances a time-accurate IGLOO in the Eulerian mode (IGLOO-coupling = '// &
          'euler): a time-accurate IGLOO hands the gas the rates of each stage. Set IGLOO-coupling = sources there'
        call MI2_Stop_All ()
      endif
      if ( hydra_obj_sim_param%MOSE_iter(c) /= 1 ) then
        write(*,'(A)') E_//'cycle '//trim(cyc)//' advances a time-accurate IGLOO, which takes each time step with MOSE: '// &
          'a coupling step is one time step of both. Set MOSE-iter = 1 there, and the number of steps in N-coupling'
        call MI2_Stop_All ()
      endif
      if ( hydra_MI2_obj%relaxation ) then
        write(*,'(A)') E_//'cycle '//trim(cyc)//' advances MOSE and IGLOO together in physical time, and relaxation = '// &
          'true would blend IGLOO''s rates of each stage with those of the stage before. Set relaxation = false'
        call MI2_Stop_All ()
      endif
      if ( obj_chemistry%N_strang /= 1 ) then
        write(*,'(A)') E_//'cycle '//trim(cyc)//' advances MOSE and IGLOO together stage by stage, and MOSE''s Strang '// &
          'splitting of the chemistry would split each stage. Use chemistry without Strang splitting'
        call MI2_Stop_All ()
      endif
      if ( obj_multirate%enabled .or. trim(MOSE_multigrid%cycle) /= 'none' ) then
        write(*,'(A)') E_//'cycle '//trim(cyc)//' advances MOSE and IGLOO together stage by stage: MOSE''s multirate '// &
          'stepping and multigrid cycles are not supported. Switch them off'
        call MI2_Stop_All ()
      endif
    enddo

  end subroutine Check_IGLOO_Cycles


  !> Before each step of cycle c a time-accurate IGLOO shares, ahead of its offer. Once in the run, MOSE's time handed
  !  to IGLOO (set_time): a text population has no time of its own until then, whichever cycles came first (a new run,
  !  a run on restored fields, a first IGLOO cycle after others), so its parcels start at MOSE's time. Once they have a
  !  time (that, or a population a restart read back), it advances only with the steps IGLOO shares: a step where it
  !  is not MOSE's follows steps IGLOO sat out, and is refused.
  subroutine Align_IGLOO_Clock ( MOSE_domain, IGLOO, c )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use IGLOO_module,          only: obj_IGLOO
    use IGLOO_Mod_Step,        only: set_time, run_time
    implicit none
    type(MOSE_domain_type), intent(in)    :: MOSE_domain
    type(obj_IGLOO),        intent(inout) :: IGLOO
    integer,                intent(in)    :: c

    if ( .not. iglooTA ) return
    if ( iglooClock ) then
      if ( .not. Same_Time( MOSE_domain%time, run_time(IGLOO) ) ) then
        write(*,'(A,I0,2(A,ES23.15),A)') E_//'cycle ', c, ' advances '//Cycle_Solvers(c)//' together in '// &
          'physical time, and MOSE is at ', MOSE_domain%time, ' s while IGLOO''s parcels are at ', run_time(IGLOO), &
          ' s: IGLOO sat out the steps between (a cycle with IGLOO-coupling = none, or one MOSE shares with ICE), '// &
          'and a time-accurate IGLOO resuming after steps it sat out is not available. Let IGLOO share every step '// &
          'from its first shared cycle on, or leave it frozen to the end of the run'
        call MI2_Stop_All ()
      endif
    endif
    if ( iglooTimeGiven ) return
    if ( .not. iglooClock ) write(*,'(A,ES15.7,A)') ' [MI2] IGLOO''s parcels start at MOSE''s time, ', &
                                                   MOSE_domain%time, ' s'
    call set_time( IGLOO, MOSE_domain%time )
    iglooClock     = .true.
    iglooTimeGiven = .true.

  end subroutine Align_IGLOO_Clock


  !> Before the first step of a cycle that shares it: MOSE and ICE are at the same time. ICE takes MOSE's when it has
  !  made no step yet (drops that start in a gas that already runs).
  subroutine Align_Clocks ( MOSE_domain, ICE_domain, c )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use ICE_Advanced_Types_m,  only: ICE_domain_type
    use ICE_Config_Types_m,    only: ICE_sim => obj_sim_param
    implicit none
    type(MOSE_domain_type), intent(in)    :: MOSE_domain
    type(ICE_domain_type),  intent(inout) :: ICE_domain
    integer,                intent(in)    :: c

    if ( Same_Time( MOSE_domain%time, ICE_domain%time ) ) return
    if ( ICE_sim%newrun .and. ICE_sim%iter_general == 0 ) then
      write(*,'(A,ES15.7,A)') ' [MI2] ICE starts at MOSE''s time, ', MOSE_domain%time, ' s'
      ICE_domain%time        = MOSE_domain%time
      ICE_sim%time_from_call = MOSE_domain%time
      return
    endif
    write(*,'(A,I0,2(A,ES23.15),A)') E_//'cycle ', c, ' advances '//Cycle_Solvers(c)//' together in physical time, '// &
      'and MOSE is at ', MOSE_domain%time, ' s while ICE is at ', ICE_domain%time, ' s. Start both from the same time'
    call MI2_Stop_All ()

  end subroutine Align_Clocks


  !> After each step of cycle c: the clock of each solver that shared it is MOSE's.
  subroutine Check_Step_Clocks ( MOSE_domain, ICE_simulation, IGLOO, c )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use ICE_Advanced_Types_m,  only: ICE_simulation_type
    use IGLOO_module,          only: obj_IGLOO
    use IGLOO_Mod_Step,        only: run_time
    implicit none
    type(MOSE_domain_type),    intent(in) :: MOSE_domain
    type(ICE_simulation_type), intent(in) :: ICE_simulation
    type(obj_IGLOO),           intent(in) :: IGLOO
    integer,                   intent(in) :: c

    if ( ICE_Shares( c ) ) then
      if ( .not. Same_Time( MOSE_domain%time, ICE_simulation%domain(1)%time ) ) &
        call Clocks_Differ( 'ICE', ICE_simulation%domain(1)%time )
    endif
    if ( IGLOO_Shares( c ) ) then
      if ( .not. Same_Time( MOSE_domain%time, run_time(IGLOO) ) ) call Clocks_Differ( 'IGLOO', run_time(IGLOO) )
    endif

  contains

    subroutine Clocks_Differ ( solver, t )
      character(len=*), intent(in) :: solver
      real(R8),         intent(in) :: t

      write(*,'(A,I0,2(A,ES23.15),A)') E_//'cycle ', c, ': the clocks of '//Step_Group(c)//' differ after the '// &
        'step: MOSE is at ', MOSE_domain%time, ' s and '//solver//' at ', t, ' s'
      call MI2_Stop_All ()

    end subroutine Clocks_Differ

  end subroutine Check_Step_Clocks


  !> The step MOSE takes in cycle c with ICE, with IGLOO, or with both, given to each. last: it ends the run, at tEnd
  !  ([HYDRA-Parameters] time-threshold), where the step is cut. ICE and IGLOO hold the gas already; IGLOO offers the
  !  step for MOSE's stages; with both, the step bounds the sum of their loads (Both_Step).
  subroutine Set_Shared_Step ( MOSE_domain, ICE_simulation, IGLOO, c, tEnd, last )
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Config_Types_m,   only: MOSE_time_scheme => obj_time_scheme
    use MOSE_Mod_dt,           only: Compute_dt
    use ICE_Advanced_Types_m,  only: ICE_simulation_type
    use ICE_Mod_Step,          only: next_step, give_step
    use IGLOO_module,          only: obj_IGLOO
    use IGLOO_Mod_Step,        only: IGLOO_next_step => next_step, IGLOO_give_step => give_step
    implicit none
    type(MOSE_domain_type),    intent(inout) :: MOSE_domain
    type(ICE_simulation_type), intent(inout) :: ICE_simulation
    type(obj_IGLOO),           intent(inout) :: IGLOO
    integer,                   intent(in)    :: c
    real(R8),                  intent(in)    :: tEnd
    logical,                   intent(out)   :: last
    character(len=:), allocatable :: why
    real(R8) :: dt, offer, iglooOffer

    ! MOSE counts its iteration before it computes its step (the CFL ramp)
    MOSE_domain%iter     = MOSE_domain%iter + 1
    MOSE_domain%dtglobal = 1.e5_R8
    call Compute_dt( MOSE_domain, MOSE_time_scheme%cfl, MOSE_time_scheme%vnn, MOSE_time_scheme%rampa_cfl_iter )
    MOSE_domain%iter     = MOSE_domain%iter - 1

    dt = MOSE_domain%dtglobal
    offer = huge(1._R8)
    if ( ICE_Shares(c) ) then
      offer = next_step( ICE_simulation%domain(1) )
      dt = min( dt, offer )
    endif
    if ( IGLOO_Shares(c) ) then
      call Check_Three_Way( c )
      iglooOffer = IGLOO_next_step( IGLOO, Step_Stages(c) )
      offer = min( offer, iglooOffer )
      if ( ICE_Shares(c) ) offer = min( offer, Both_Step( ICE_simulation%domain(1), iglooOffer ) )
      dt = min( dt, offer )
    endif
    if ( .not. (dt > 0._R8 .and. ieee_is_finite(dt)) ) then
      write(*,'(A,ES15.7,A)') E_//'the time step of '//Step_Group(c)//' is ', dt, ' s'
      call MI2_Stop_All ()
    endif

    last = MOSE_domain%time + dt >= tEnd*(1._R8 - TOL_TIME)
    ! the end of the run, never past an offer: a last step short of tEnd by TOL_TIME tEnd still ends the run
    if ( last ) dt = min( tEnd - MOSE_domain%time, offer )

    MOSE_domain%dtglobal = dt
    if ( ICE_Shares(c) ) then
      call give_step( ICE_simulation%domain(1), dt, why )
      if ( len(why) > 0 ) then
        write(*,'(A)') E_//'ICE does not take the time step of '//Step_Group(c)//': '//why
        call MI2_Stop_All ()
      endif
    endif
    if ( IGLOO_Shares(c) ) then
      call IGLOO_give_step( IGLOO, dt, why )
      if ( len(why) > 0 ) then
        write(*,'(A)') E_//'IGLOO does not take the time step of '//Step_Group(c)//': '//why
        call MI2_Abort ()
      endif
    endif

  end subroutine Set_Shared_Step


  !> The run has reached tEnd ([HYDRA-Parameters] time-threshold).
  pure logical function Run_Time_Reached ( t, tEnd )
    implicit none
    real(R8), intent(in) :: t, tEnd

    Run_Time_Reached = t >= tEnd*(1._R8 - TOL_TIME)

  end function Run_Time_Reached


  pure logical function Same_Time ( a, b )
    implicit none
    real(R8), intent(in) :: a, b

    Same_Time = abs(a - b) <= TOL_TIME*max(abs(a), abs(b))

  end function Same_Time

end module hydraMI2_Shared_Step
