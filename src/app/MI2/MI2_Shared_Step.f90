!> MOSE and ICE advanced together in physical time: in a cycle that runs both, time-accurate, each coupling step is one
!  time step that the two take together.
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
!  This module holds the rules of such a cycle and the step; the sequence is in hydra_MI2 (Advance_Together).
module hydraMI2_Shared_Step
  use iso_fortran_env, only: R8 => real64

  implicit none
  private

  public :: Shares_Step, Check_Shared_Cycles, Align_Clocks, Set_Shared_Step, Run_Time_Reached
  public :: Step_Stages, Last_Stage_Weight

  !> The two clocks agree, and the end of the run is reached, to this part of the time.
  real(R8), parameter :: TOL_TIME = 1.e-12_R8

  character(len=*), parameter :: E_ = ' [ERROR] MI2: '

contains

  !> Cycle c advances MOSE and ICE together in physical time.
  logical function Shares_Step ( c )
    use hydra_Config_Types_m,    only: hydra_obj_sim_param
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    use MOSE_Config_Types_m,     only: MOSE_time_scheme => obj_time_scheme
    use ICE_Config_Types_m,      only: ICE_time_scheme  => obj_time_scheme
    implicit none
    integer, intent(in) :: c

    Shares_Step = .false.
    if ( .not. hydra_MI2_obj%run_ICE ) return
    if ( .not. (MOSE_time_scheme%time_accurate .and. ICE_time_scheme%time_accurate) ) return
    Shares_Step = hydra_obj_sim_param%MOSE_iter(c) > 0 .and. hydra_MI2_obj%ICE_iter(c) > 0

  end function Shares_Step


  !> The stages a shared step takes together: those of the time-scheme MOSE and ICE share, 1 when theirs differ (each
  !  then takes its own stages in its step, and the coupling is first order).
  integer function Step_Stages ()
    use MOSE_Config_Types_m, only: MOSE_time_scheme => obj_time_scheme
    implicit none

    Step_Stages = 1
    if ( MOSE_time_scheme%n_RK == ICE_Stages() ) Step_Stages = MOSE_time_scheme%n_RK

  end function Step_Stages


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


  !> After the solvers' setup and each re-read of the schedule: what a cycle that advances MOSE and ICE together in
  !  physical time needs.
  subroutine Check_Shared_Cycles ()
    use hydra_Config_Types_m,    only: hydra_obj_sim_param
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    use MOSE_Config_Types_m,     only: MOSE_time_scheme => obj_time_scheme, obj_chemistry, obj_multirate, &
                                       MOSE_multigrid => obj_multigrid
    use ICE_Config_Types_m,      only: ICE_time_scheme  => obj_time_scheme
    implicit none
    character(len=12) :: cyc
    integer :: c
    logical, save :: noted = .false.

    if ( .not. hydra_MI2_obj%run_ICE ) return
    do c = 1, size(hydra_obj_sim_param%MOSE_iter)
      if ( hydra_obj_sim_param%MOSE_iter(c) <= 0 .or. hydra_MI2_obj%ICE_iter(c) <= 0 ) cycle
      write(cyc,'(I0)') c
      if ( MOSE_time_scheme%time_accurate .neqv. ICE_time_scheme%time_accurate ) then
        write(*,'(A)') E_//'cycle '//trim(cyc)//' advances MOSE and ICE together, and only '// &
          trim(merge('MOSE', 'ICE ', MOSE_time_scheme%time_accurate))//' is time-accurate: the two need the same '// &
          'clock. Set time-accurate to the same value in [MOSE-Numerics] and [ICE-Numerics], or advance them in '// &
          'separate cycles'
        error stop 1
      endif
      if ( .not. Shares_Step(c) ) cycle
      if ( hydra_obj_sim_param%MOSE_iter(c) /= 1 .or. hydra_MI2_obj%ICE_iter(c) /= 1 ) then
        write(*,'(A)') E_//'cycle '//trim(cyc)//' advances MOSE and ICE together in physical time: a coupling step '// &
          'is one time step of both. Set MOSE-iter = 1 and ICE-iter = 1 there, and the number of steps in N-coupling'
        error stop 1
      endif
      if ( hydra_MI2_obj%run_IGLOO ) then
        write(*,'(A)') E_//'cycle '//trim(cyc)//' advances MOSE and ICE together in physical time, and IGLOO runs '// &
          'too: the three are not coupled in physical time. Remove IGLOO-coupling, or advance MOSE and ICE in separate '// &
          'cycles'
        error stop 1
      endif
      if ( MOSE_time_scheme%n_RK /= ICE_Stages() .and. .not. noted ) then
        write(*,'(A)') ' [MI2] cycle '//trim(cyc)//' advances MOSE and ICE together in physical time with different '// &
          'time-schemes: each takes its own stages in the step, and the coupling is first order. The same RK2 or RK3 '// &
          'in [MOSE-Numerics] and [ICE-Numerics] couples them stage by stage, at the scheme''s order'
        noted = .true.
      endif
      if ( Step_Stages() > 1 ) then
        if ( obj_chemistry%N_strang /= 1 ) then
          write(*,'(A)') E_//'cycle '//trim(cyc)//' advances MOSE and ICE together stage by stage, and MOSE''s '// &
            'Strang splitting of the chemistry would split each stage. Use time-scheme = euler, or chemistry '// &
            'without Strang splitting'
          error stop 1
        endif
        if ( obj_multirate%enabled .or. trim(MOSE_multigrid%cycle) /= 'none' ) then
          write(*,'(A)') E_//'cycle '//trim(cyc)//' advances MOSE and ICE together stage by stage: MOSE''s '// &
            'multirate stepping and multigrid cycles are not supported. Switch them off'
          error stop 1
        endif
      endif
    enddo

  end subroutine Check_Shared_Cycles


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
    write(*,'(A,I0,2(A,ES23.15),A)') E_//'cycle ', c, ' advances MOSE and ICE together in physical time, and MOSE is '// &
      'at ', MOSE_domain%time, ' s while ICE is at ', ICE_domain%time, ' s. Start both from the same time'
    error stop 1

  end subroutine Align_Clocks


  !> The step MOSE and ICE take together, given to both. last: it ends the run, at tEnd ([HYDRA-Parameters]
  !  time-threshold), where the step is cut. ICE holds the gas already.
  subroutine Set_Shared_Step ( MOSE_domain, ICE_domain, tEnd, last )
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Config_Types_m,   only: MOSE_time_scheme => obj_time_scheme
    use MOSE_Mod_dt,           only: Compute_dt
    use ICE_Advanced_Types_m,  only: ICE_domain_type
    use ICE_Mod_Step,          only: next_step, give_step
    implicit none
    type(MOSE_domain_type), intent(inout) :: MOSE_domain
    type(ICE_domain_type),  intent(inout) :: ICE_domain
    real(R8),               intent(in)    :: tEnd
    logical,                intent(out)   :: last
    character(len=:), allocatable :: why
    real(R8) :: dt

    ! MOSE counts its iteration before it computes its step (the CFL ramp)
    MOSE_domain%iter     = MOSE_domain%iter + 1
    MOSE_domain%dtglobal = 1.e5_R8
    call Compute_dt( MOSE_domain, MOSE_time_scheme%cfl, MOSE_time_scheme%vnn, MOSE_time_scheme%rampa_cfl_iter )
    MOSE_domain%iter     = MOSE_domain%iter - 1

    dt = min( MOSE_domain%dtglobal, next_step( ICE_domain ) )
    if ( .not. (dt > 0._R8 .and. ieee_is_finite(dt)) ) then
      write(*,'(A,ES15.7,A)') E_//'the time step of MOSE and ICE is ', dt, ' s'
      error stop 1
    endif

    last = MOSE_domain%time + dt >= tEnd*(1._R8 - TOL_TIME)
    if ( last ) dt = tEnd - MOSE_domain%time

    MOSE_domain%dtglobal = dt
    call give_step( ICE_domain, dt, why )
    if ( len(why) > 0 ) then
      write(*,'(A)') E_//'ICE does not take the time step of MOSE and ICE: '//why
      error stop 1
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
