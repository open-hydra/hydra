!> The FAS cycle of MOSE and FUSS together ([HYDRA-Multigrid] cycle = v, w). Each solver's own cycle freezes its
!  coupled walls (adiabatic) on its coarse levels; here every level keeps the coupling, and the forcing is built with
!  the walls of the restricted states, so a converged fine solution gets zero corrections. After the smoothing steps
!  of a coupling step on the running level:
!
!    Level(m):  m coarse: pre-iter coupled smoothing steps (coarse-iter on the coarsest level)
!               walls(m); both restrict to m+1
!               walls(m+1); both build the forcing of m+1
!               Level(m+1), once (v) or twice (w; once on the coarsest)
!               both correct m from m+1
!               m coarse: post-iter coupled smoothing steps
!
!  A coupled smoothing step is walls(m), FUSS's step, MOSE's step. Steady runs, FUSS with cons (the set-ups check).
module hydraMF_Mod_FAS
  use iso_fortran_env, only: R8 => real64

  implicit none
  private
  public :: FAS_Setup_Flags, Cycle_Due, Coupled_Cycle

contains

  !> Before the solvers' set-up: with a cycle, both allocate its arrays and run their checks (HYDRA_FAS)
  subroutine FAS_Setup_Flags ()
    use hydra_Config_Types_m, only: hydra_obj_multigrid, hydra_obj_sim_param
    use MOSE_Config_Types_m,  only: MOSE_sim_param => obj_sim_param
    use FUSS_Config_Types_m,  only: FUSS_sim_param => obj_sim_param
    use MOSE_Mod_MPI,         only: MOSE_mpi_stop_all => mpi_stop_all
    implicit none

    if ( trim(hydra_obj_multigrid%cycle) == 'none' ) return
    if ( hydra_obj_multigrid%MGL < 2 ) &
      call MOSE_mpi_stop_all ( '[HYDRA-Multigrid] cycle needs levels >= 2, or cycle = none' )
    if ( hydra_obj_sim_param%time_accurate ) &
      call MOSE_mpi_stop_all ( '[HYDRA-Multigrid] cycle works on steady runs only (time-accurate = false)' )
    MOSE_sim_param%HYDRA_FAS = .true.
    FUSS_sim_param%HYDRA_FAS = .true.

  end subroutine FAS_Setup_Flags


  !> A cycle follows this coupling step: cycle /= none (re-read during the run), mgl has coarser levels and both
  !  solvers are on it, the run goes on, and mgl has reached cycle-start
  logical function Cycle_Due ( MOSE_simulation, mgl )
    use hydra_Config_Types_m,  only: hydra_obj_multigrid, hydra_obj_sim_param
    use MOSE_Advanced_Types_m, only: MOSE_simulation_type
    use MOSE_Config_Types_m,   only: MOSE_sim_param => obj_sim_param, MOSE_multigrid => obj_multigrid
    use FUSS_Config_Types_m,   only: FUSS_sim_param => obj_sim_param, FUSS_multigrid => obj_multigrid
    use MOSE_Mod_MPI,          only: MOSE_mpi_stop_all => mpi_stop_all
    implicit none
    type(MOSE_simulation_type), intent(in) :: MOSE_simulation
    integer,                    intent(in) :: mgl

    Cycle_Due = .false.
    if ( trim(hydra_obj_multigrid%cycle) == 'none' ) return
    if ( .not. MOSE_sim_param%HYDRA_FAS ) &
      call MOSE_mpi_stop_all ( '[HYDRA-Multigrid] cycle: the run started without the cycle, which cannot be '// &
                               'switched on during the run (its arrays exist only when it is on at set-up)' )
    if ( hydra_obj_sim_param%time_accurate ) &
      call MOSE_mpi_stop_all ( '[HYDRA-Multigrid] cycle works on steady runs only (time-accurate = false)' )
    if ( mgl >= hydra_obj_multigrid%MGL ) return
    if ( MOSE_multigrid%MG_level /= mgl .or. FUSS_multigrid%MG_level /= mgl ) return
    ! The run ends when both solvers end on the same step (a solver ending alone goes on)
    if ( MOSE_sim_param%TODO > 2 .and. FUSS_sim_param%TODO > 2 ) return
    if ( MOSE_simulation%domain(mgl)%iter < hydra_obj_multigrid%cycle_start ) return
    Cycle_Due = .true.

  end function Cycle_Due


  !> One cycle of the two solvers rooted at the running level mgl. coupled: the run has coupled walls.
  subroutine Coupled_Cycle ( FUSS_simulation, MOSE_simulation, mgl, coupled )
    use hydra_Config_Types_m,          only: hydra_obj_multigrid
    use MOSE_Config_Types_m,           only: MOSE_multigrid => obj_multigrid
    use FUSS_Advanced_Types_m,         only: FUSS_simulation_type
    use MOSE_Advanced_Types_m,         only: MOSE_simulation_type
    use MOSE_Mod_FAS,                  only: MOSE_Cycle_Begin => FAS_Cycle_Begin, MOSE_Cycle_End => FAS_Cycle_End, &
                                             MOSE_Smooth => FAS_Smooth, MOSE_Restrict => FAS_Restrict, &
                                             MOSE_Forcing => FAS_Forcing, MOSE_Correct => FAS_Correct
    use FUSS_Mod_FAS,                  only: FUSS_Cycle_End => FAS_Cycle_End, FUSS_Smooth => FAS_Smooth, &
                                             FUSS_Restrict => FAS_Restrict, FUSS_Forcing => FAS_Forcing, &
                                             FUSS_Correct => FAS_Correct
    use hydraMF_Mod_BC_Coupled_Fluxes, only: BC_Coupled_Fluxes
    use hydra_Mod_Timers,              only: timer_fuss_begin, timer_fuss_end, timer_fluid_begin, timer_fluid_end, &
                                             timer_coup_begin, timer_coup_end
    implicit none
    type(FUSS_simulation_type), intent(inout) :: FUSS_simulation
    type(MOSE_simulation_type), intent(inout) :: MOSE_simulation
    integer,                    intent(in)    :: mgl
    logical,                    intent(in)    :: coupled
    ! Local
    integer  :: nlev, mu
    real(R8) :: ramp

    nlev = hydra_obj_multigrid%MGL
    mu = 0
    if ( trim(hydra_obj_multigrid%cycle) == 'w' ) mu = 1

    ! cycle-turbulence-start counts from hydra's cycle-start
    MOSE_multigrid%cycle_start = hydra_obj_multigrid%cycle_start
    call MOSE_Cycle_Begin ( MOSE_simulation%domain, ramp )
    call Level ( mgl, mu )
    call MOSE_Cycle_End ()
    call FUSS_Cycle_End ( mgl )

  contains

    !> Level m of the cycle (module header)
    recursive subroutine Level ( m, mu_m )
      integer, intent(in) :: m, mu_m
      integer :: n, imu, next_mu

      if ( m > mgl ) then
        n = hydra_obj_multigrid%pre_iter
        if ( m == nlev ) n = hydra_obj_multigrid%coarse_iter
        call Smooth ( m, n )
      endif
      if ( m == nlev ) return

      call Walls ( m )
      call timer_fuss_begin()
      call FUSS_Restrict ( FUSS_simulation, m )
      call timer_fuss_end()
      call timer_fluid_begin()
      call MOSE_Restrict ( MOSE_simulation%domain, m, ramp, No_Source )
      call timer_fluid_end()

      call Walls ( m + 1 )
      call timer_fuss_begin()
      call FUSS_Forcing ( FUSS_simulation, m )
      call timer_fuss_end()
      call timer_fluid_begin()
      call MOSE_Forcing ( MOSE_simulation%domain, m, No_Source )
      call timer_fluid_end()

      do imu = 0, mu_m
        next_mu = mu_m
        if ( m == nlev - 2 ) next_mu = 0
        call Level ( m + 1, next_mu )
      enddo

      call timer_fuss_begin()
      call FUSS_Correct ( FUSS_simulation, m )
      call timer_fuss_end()
      call timer_fluid_begin()
      call MOSE_Correct ( MOSE_simulation%domain, m )
      call timer_fluid_end()

      if ( m > mgl ) call Smooth ( m, hydra_obj_multigrid%post_iter )

    end subroutine Level

    !> n coupled smoothing steps of the coarse level m: walls, FUSS's step, MOSE's step
    subroutine Smooth ( m, n )
      integer, intent(in) :: m, n
      integer :: i

      do i = 1, n
        call Walls ( m )
        call timer_fuss_begin()
        call FUSS_Smooth ( FUSS_simulation, m, 1, FUSS_No_Source )
        call timer_fuss_end()
        call timer_fluid_begin()
        call MOSE_Smooth ( MOSE_simulation%domain, m, 1, ramp, No_Source )
        call timer_fluid_end()
      enddo

    end subroutine Smooth

    !> The coupled walls of level m from both solvers' state of the level
    subroutine Walls ( m )
      integer, intent(in) :: m

      if ( .not. coupled ) return
      call timer_coup_begin()
      call BC_Coupled_Fluxes ( FUSS_simulation%domain(m), MOSE_simulation%domain(m), m )
      call timer_coup_end()

    end subroutine Walls

  end subroutine Coupled_Cycle


  subroutine No_Source ()
  end subroutine No_Source

  ! FUSS calls its hook with the domain, through the checked interface
  ! FUSS_Hook_Interface_m::external_function_if; an argument-less dummy does not match it.
  subroutine FUSS_No_Source ( domain )
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
  end subroutine FUSS_No_Source

end module hydraMF_Mod_FAS
