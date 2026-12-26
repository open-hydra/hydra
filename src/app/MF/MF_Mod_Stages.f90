!> MOSE and FUSS advanced together stage by stage: a partitioned Runge-Kutta scheme of order 2 or 3.
!
!  In a time-accurate run whose solvers use the same RK2 or RK3 ([MOSE-Numerics] and [FUSS-Numerics] time-scheme), a
!  coupling step is one step of the scheme for the two together. Each stage
!
!    1. sets the coupled walls from the stage's state of both solvers (BC_Coupled_Fluxes, once); a coupled ablating wall
!       (FUSS 307) takes the coefficient of the gas's stage (Ablation_To_FUSS, from the second stage on: the first has
!       the values handed before FUSS's Begin, whose pressure solve opens the face at their p_w)
!    2. takes FUSS's stage, hands its wall temperature and mass flux to MOSE (Ablation_To_MOSE), then takes MOSE's
!
!  so both evaluate their right-hand side at the same coupled state, each combines its stages with the same Shu-Osher
!  weights, and MOSE's stage blows at the wall temperature and with the mass flux of FUSS's. The heat across a 103 face
!  is the same on both sides at every stage; across a 307 face the coefficient is that of the gas's stage at the wall
!  temperature of the previous stage, so the coupling of an ablating wall is first order. With
!  euler, or schemes that differ, the coupling step stays the sequence of hydra_MF: each solver takes its own stages,
!  and the coupling is first order.
!
!  The exchange for FUSS's stage k is formed from MOSE's state after its stage k-1: Gas_To_Solid refuses to make it
!  unless the step has taken k-1 of FUSS's stages and as many of MOSE's, and FUSS's Begin and each of its stages
!  refuse to run unless the exchange for that stage has been made (Exchange_Made).
module hydraMF_Mod_Stages
  use iso_fortran_env, only: R8 => real64

  implicit none
  private
  public :: Stages_Shared, Check_Shared_Stages, Advance_Stages

  ! The stages of the current step each solver has taken: Solid_Stage and Gas_Stage add one at their end, Advance_Stages
  ! sets both to 0 where the step begins; Gas_To_Solid compares them. exch_stage: the stage the step's last exchange
  ! of the 307 faces was made for (Gas_To_Solid sets it; 0 where the step begins), asked for by Exchange_Made
  integer, save :: solid_done = 0, gas_done = 0, exch_stage = 0

contains

  !> The run advances MOSE and FUSS stage by stage: time-accurate, with the same RK2 or RK3.
  logical function Stages_Shared ()
    use hydra_Config_Types_m, only: hydra_obj_sim_param
    use MOSE_Config_Types_m,  only: MOSE_time_scheme => obj_time_scheme
    use FUSS_Config_Types_m,  only: FUSS_time_scheme => obj_time_scheme
    implicit none

    Stages_Shared = hydra_obj_sim_param%time_accurate .and. MOSE_time_scheme%n_RK > 1 .and. &
                    MOSE_time_scheme%n_RK == FUSS_time_scheme%n_RK

  end function Stages_Shared


  !> At every step of a run advanced stage by stage: what it needs. Every rank reads the same input: they stop
  !  together. Once, a note when the time-schemes differ.
  subroutine Check_Shared_Stages ()
    use hydra_Config_Types_m, only: hydra_obj_multigrid
    use MOSE_Config_Types_m,  only: MOSE_time_scheme => obj_time_scheme, obj_chemistry, obj_multirate, &
                                    MOSE_multigrid => obj_multigrid
    use FUSS_Config_Types_m,  only: FUSS_time_scheme => obj_time_scheme, FUSS_multigrid => obj_multigrid
    use MOSE_Mod_MPI,         only: MOSE_mpi_stop_all => mpi_stop_all, mpi_is_root
    use hydra_Config_Types_m, only: hydra_obj_sim_param
    implicit none
    character(len=*), parameter :: E_ = 'time-accurate MOSE and FUSS advance together stage by stage: '
    logical, save :: noted = .false.

    if ( hydra_obj_sim_param%time_accurate .and. MOSE_time_scheme%n_RK /= FUSS_time_scheme%n_RK .and. &
         .not. noted ) then
      if ( mpi_is_root ) write(*,'(A)') ' [MF] MOSE and FUSS have different time-schemes: each takes its own '// &
        'stages in the step, and the coupling is first order. The same RK2 or RK3 in [MOSE-Numerics] and '// &
        '[FUSS-Numerics] couples them stage by stage, at the scheme''s order'
      noted = .true.
    endif
    if ( .not. Stages_Shared() ) return
    if ( obj_chemistry%N_strang /= 1 ) &
      call MOSE_mpi_stop_all ( E_//'MOSE''s Strang splitting of the chemistry would split each stage. Use '// &
                               'time-scheme = euler, or chemistry without Strang splitting' )
    if ( obj_multirate%enabled ) &
      call MOSE_mpi_stop_all ( E_//'MOSE''s multirate stepping is not supported. Switch it off' )
    if ( hydra_obj_multigrid%MGL > 1 .or. trim(MOSE_multigrid%cycle) /= 'none' .or. &
         trim(FUSS_multigrid%cycle) /= 'none' ) &
      call MOSE_mpi_stop_all ( E_//'multigrid is not supported. Use one grid level and cycle = none' )

  end subroutine Check_Shared_Stages


  !> One coupling step of the scheme for the two, at the dtglobal Fix_Global_dt gave both. coupled: the run has
  !  coupled walls. MOSE's Begin first: it may move MOSE's state (equilibrium chemistry), and the exchange of the 307
  !  faces before FUSS's Begin reads the state of MOSE's first stage
  subroutine Advance_Stages ( FUSS_simulation, MOSE_simulation, coupled )
    use FUSS_Advanced_Types_m,         only: FUSS_simulation_type
    use MOSE_Advanced_Types_m,         only: MOSE_simulation_type
    use MOSE_Config_Types_m,           only: MOSE_time_scheme => obj_time_scheme
    use FUSS_Mod_Explicit,             only: FUSS_Begin => Shared_Step_Begin, FUSS_End => Shared_Step_End
    use MOSE_Mod_Explicit,             only: MOSE_Begin => Shared_Step_Begin, MOSE_End => Shared_Step_End
    use hydraMF_Mod_BC_Coupled_Fluxes, only: BC_Coupled_Fluxes
    use hydraMF_Lib_Ablation,          only: Ablation_To_MOSE, Ablation_Stages_Begin, Ablation_Dump_Stages
    use hydra_Mod_Timers,              only: timer_coup_begin, timer_coup_end
    implicit none
    type(FUSS_simulation_type), intent(inout) :: FUSS_simulation
    type(MOSE_simulation_type), intent(inout) :: MOSE_simulation
    logical,                    intent(in)    :: coupled
    integer :: k

    solid_done = 0
    gas_done   = 0
    exch_stage = 0
    if ( coupled ) call Ablation_Stages_Begin ()
    call MOSE_Begin ( MOSE_simulation%domain )
    if ( coupled ) then
      call timer_coup_begin()
      call Gas_To_Solid ( FUSS_simulation, MOSE_simulation, 1 )
      call timer_coup_end()
    endif
    if ( coupled ) call Exchange_Made ( 1, 'Begin' )
    call FUSS_Begin ( FUSS_simulation%domain, FUSS_No_Source )

    do k = 1, MOSE_time_scheme%n_RK
      if ( coupled ) then
        call timer_coup_begin()
        call BC_Coupled_Fluxes ( FUSS_simulation%domain(1), MOSE_simulation%domain(1), 1 )
        if ( k > 1 ) call Gas_To_Solid ( FUSS_simulation, MOSE_simulation, k )
        call timer_coup_end()
      endif
      call Solid_Stage ( FUSS_simulation, MOSE_simulation, coupled, k )
      if ( coupled ) then
        call timer_coup_begin()
        call Ablation_To_MOSE ( FUSS_simulation%domain(1), MOSE_simulation%domain(1), 1 )
        call timer_coup_end()
      endif
      call Gas_Stage ( FUSS_simulation, MOSE_simulation, coupled, k )
    enddo

    call FUSS_End ( FUSS_simulation%domain )
    call MOSE_End ( MOSE_simulation%domain )
    if ( coupled ) call Ablation_Dump_Stages ( FUSS_simulation%domain(1), MOSE_time_scheme%n_RK )

  end subroutine Advance_Stages


  !> The exchange of the 307 faces for FUSS's stage k (Ablation_To_FUSS): the coefficient formed from MOSE's state
  !  after its stage k-1 (k = 1: after MOSE's Begin, before FUSS's). The test of that order is held here with the call,
  !  as the reads sit with their stages: the step must have taken k-1 of FUSS's stages and as many of MOSE's (0 and
  !  0 before FUSS's Begin). An exchange made after FUSS's stage k, or one for stage k+1 made before MOSE's stage k,
  !  finds one of FUSS's stages more; one labelled with another stage finds a count that is not k-1: both stop.
  !  FUSS's count moves at the END of Solid_Stage, so that an exchange made again inside FUSS's stage (an iteration of
  !  the stage) still finds k-1 of each. Every rank keeps the same counts: all stop together
  subroutine Gas_To_Solid ( FUSS_simulation, MOSE_simulation, k, retry )
    use FUSS_Advanced_Types_m, only: FUSS_simulation_type
    use MOSE_Advanced_Types_m, only: MOSE_simulation_type
    use hydraMF_Lib_Ablation,  only: Ablation_To_FUSS
    use MOSE_Mod_MPI,          only: MOSE_mpi_stop_all => mpi_stop_all
    implicit none
    type(FUSS_simulation_type), intent(inout) :: FUSS_simulation
    type(MOSE_simulation_type), intent(in)    :: MOSE_simulation
    integer,                    intent(in)    :: k
    logical,          optional, intent(in)    :: retry   !< a retry of FUSS's stage k (stage-iterations), passed on
    character(len=12) :: a, b, c

    if ( gas_done /= solid_done .or. k /= solid_done + 1 ) then
      write (a,'(I0)') k
      write (b,'(I0)') solid_done
      write (c,'(I0)') gas_done
      call MOSE_mpi_stop_all ( 'Gas_To_Solid: the exchange of the coupled ablating walls (307) for FUSS''s stage '// &
        trim(a)//' was called after '//trim(b)//' of FUSS''s stages of the step and '//trim(c)//' of MOSE''s: it '// &
        'comes after k-1 of FUSS''s stages and as many of MOSE''s (MOSE''s stage k-1, then the exchange, then '// &
        'FUSS''s stage k)' )
    endif
    call Ablation_To_FUSS ( FUSS_simulation%domain(1), MOSE_simulation%domain(1), 1, stage = k, retry = retry )
    exch_stage = k

  end subroutine Gas_To_Solid


  !> Before FUSS's Begin (k = 1) and before each of FUSS's stages (k), when the run has coupled walls: the step's
  !  last exchange of the 307 faces was made for stage k. Gas_To_Solid tests the order of the exchanges that are
  !  made; one that is left out is seen here, before FUSS runs with the values of the stage before. An exchange made
  !  again inside FUSS's stage k leaves k. Every rank keeps the same count: all stop together
  subroutine Exchange_Made ( k, what )
    use MOSE_Mod_MPI, only: MOSE_mpi_stop_all => mpi_stop_all
    implicit none
    integer,          intent(in) :: k
    character(len=*), intent(in) :: what   !< 'Begin' or 'stage'
    character(len=12) :: n, b
    character(len=20) :: a

    if ( exch_stage == k ) return
    write (n,'(I0)') k
    write (b,'(I0)') exch_stage
    a = 'Begin'
    if ( what /= 'Begin' ) a = 'stage '//trim(n)
    call MOSE_mpi_stop_all ( 'Exchange_Made: FUSS''s '//trim(a)//' was about to run without the exchange of the '// &
      'coupled ablating walls (307) for it: the last one made in this step was for stage '//trim(b)//' (0: none). '// &
      'Gas_To_Solid comes before FUSS''s Begin for stage 1, and before each later stage of FUSS' )

  end subroutine Exchange_Made


  !> FUSS's stage k of the stage-by-stage step, and right after it the read of what the stage gave each 307 face
  !  (side F of [HYDRA-Ablation] handover-dump): the values the hand-over (Ablation_To_MOSE) then copies to MOSE's
  !  partners. One routine, the only caller of FUSS's stage on this path, so that the read cannot be moved away from
  !  the stage it reads; Gas_Stage is its counterpart (test/coupled-307/check.py (g)). It counts the stage at its end
  !  (Gas_To_Solid), and asks for its exchange at its beginning (Exchange_Made). With [HYDRA-Ablation]
  !  stage-iterations the stage is opened, evaluated again after each retried exchange, then updated: the retries and
  !  their exchanges are made here only, inside the stage
  subroutine Solid_Stage ( FUSS_simulation, MOSE_simulation, coupled, k )
    use FUSS_Advanced_Types_m, only: FUSS_simulation_type
    use MOSE_Advanced_Types_m, only: MOSE_simulation_type
    use FUSS_Mod_Explicit,     only: FUSS_Stage => Shared_Step_Stage, FUSS_Stage_Open => Shared_Step_Stage_Open, &
                                     FUSS_Stage_Retry => Shared_Step_Stage_Retry, &
                                     FUSS_Stage_Update => Shared_Step_Stage_Update
    use hydraMF_Lib_Ablation,  only: Ablation_Handover, Ablation_Stage_Iterations, Ablation_Iterate_Begin, &
                                     Ablation_Iterate_Trial, Ablation_Iterate_Test, Ablation_Iterate_End
    use hydra_Mod_Timers,      only: timer_fuss_begin, timer_fuss_end, timer_coup_begin, timer_coup_end
    implicit none
    type(FUSS_simulation_type), intent(inout) :: FUSS_simulation
    type(MOSE_simulation_type), intent(inout) :: MOSE_simulation   ! the iteration's trials go to MOSE's partners
    logical,                    intent(in)    :: coupled
    integer,                    intent(in)    :: k
    integer :: it
    logical :: iterate, more

    if ( coupled ) call Exchange_Made ( k, 'stage' )
    iterate = .false.
    if ( coupled ) iterate = Ablation_Stage_Iterations() > 0
    call timer_fuss_begin()
    if ( iterate ) then
      ! [HYDRA-Ablation] stage-iterations: the stage's residual, then retries of it until every 307
      ! face's coefficient is taken at the wall temperature FUSS computes with it (a secant per face, to seb-tol),
      ! then the update from the last evaluation. Each retry's exchange is made here, inside FUSS's stage k, and
      ! passes the order test as the stage's own exchange did (Gas_To_Solid)
      call FUSS_Stage_Open ( FUSS_simulation%domain, k, FUSS_No_Source )
      call Ablation_Iterate_Begin ( FUSS_simulation%domain(1), k, more )
      it = 0
      do while ( more .and. it < Ablation_Stage_Iterations() )
        it = it + 1
        call timer_fuss_end()
        call timer_coup_begin()
        call Ablation_Iterate_Trial ( FUSS_simulation%domain(1), MOSE_simulation%domain(1), 1 )
        call Gas_To_Solid ( FUSS_simulation, MOSE_simulation, k, retry = .true. )
        call timer_coup_end()
        call timer_fuss_begin()
        call FUSS_Stage_Retry ( FUSS_simulation%domain, k, FUSS_No_Source )
        call Ablation_Iterate_Test ( FUSS_simulation%domain(1), more )
      enddo
      call Ablation_Iterate_End ( FUSS_simulation%domain(1) )
      call FUSS_Stage_Update ( FUSS_simulation%domain, k )
    else
      call FUSS_Stage ( FUSS_simulation%domain, k, FUSS_No_Source )
    endif
    call timer_fuss_end()
    if ( coupled ) then
      call timer_coup_begin()
      call Ablation_Handover ( 'F', FUSS_simulation%domain(1), MOSE_simulation%domain(1), 1, k )
      call timer_coup_end()
    endif
    solid_done = solid_done + 1

  end subroutine Solid_Stage


  !> The read of the T_w and mdot MOSE's partners of the 307 faces hold, the values its blowing kernel reads (side G
  !  of [HYDRA-Ablation] handover-dump), and right after it MOSE's stage k. One routine, the only caller of MOSE's
  !  stage on this path, so that the read cannot be moved away from the stage that blows with those values. It
  !  counts the stage at its end (Gas_To_Solid)
  subroutine Gas_Stage ( FUSS_simulation, MOSE_simulation, coupled, k )
    use FUSS_Advanced_Types_m, only: FUSS_simulation_type
    use MOSE_Advanced_Types_m, only: MOSE_simulation_type
    use MOSE_Mod_Explicit,     only: MOSE_Stage => Shared_Step_Stage
    use hydraMF_Lib_Ablation,  only: Ablation_Handover
    use hydra_Mod_Timers,      only: timer_fluid_begin, timer_fluid_end, timer_coup_begin, timer_coup_end
    implicit none
    type(FUSS_simulation_type), intent(in)    :: FUSS_simulation
    type(MOSE_simulation_type), intent(inout) :: MOSE_simulation
    logical,                    intent(in)    :: coupled
    integer,                    intent(in)    :: k

    if ( coupled ) then
      call timer_coup_begin()
      call Ablation_Handover ( 'G', FUSS_simulation%domain(1), MOSE_simulation%domain(1), 1, k )
      call timer_coup_end()
    endif
    call timer_fluid_begin()
    call MOSE_Stage ( MOSE_simulation%domain, k, No_Source )
    call timer_fluid_end()
    gas_done = gas_done + 1

  end subroutine Gas_Stage


  subroutine No_Source ()
  end subroutine No_Source

  ! FUSS calls its hook with the domain, through the checked interface
  ! FUSS_Hook_Interface_m::external_function_if; an argument-less dummy does not match it.
  subroutine FUSS_No_Source ( domain )
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
  end subroutine FUSS_No_Source

end module hydraMF_Mod_Stages
