!> MOSE and FUSS advanced together stage by stage: a partitioned Runge-Kutta scheme of order 2 or 3.
!
!  In a time-accurate run whose solvers use the same RK2 or RK3 ([MOSE-Numerics] and [FUSS-Numerics] time-scheme), a
!  coupling step is one step of the scheme for the two together. Each stage
!
!    1. sets the coupled walls from the stage's state of both solvers (BC_Coupled_Fluxes, once)
!    2. takes FUSS's stage, then MOSE's, each with those walls
!
!  so both evaluate their right-hand side at the same coupled state, and each combines its stages with the same
!  Shu-Osher weights. The heat the gas gives the wall is then the heat the wall receives at every stage, and the step
!  is of the scheme's order for the coupled system. With euler, or schemes that differ, the coupling step stays the
!  sequence of hydra_MF: each solver takes its own stages, and the coupling is first order.
module hydraMF_Mod_Stages
  use iso_fortran_env, only: R8 => real64

  implicit none
  private
  public :: Stages_Shared, Check_Shared_Stages, Advance_Stages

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
  !  coupled walls.
  subroutine Advance_Stages ( FUSS_simulation, MOSE_simulation, coupled )
    use FUSS_Advanced_Types_m,         only: FUSS_simulation_type
    use MOSE_Advanced_Types_m,         only: MOSE_simulation_type
    use MOSE_Config_Types_m,           only: MOSE_time_scheme => obj_time_scheme
    use FUSS_Mod_Explicit,             only: FUSS_Begin => Shared_Step_Begin, FUSS_Stage => Shared_Step_Stage, &
                                             FUSS_End => Shared_Step_End
    use MOSE_Mod_Explicit,             only: MOSE_Begin => Shared_Step_Begin, MOSE_Stage => Shared_Step_Stage, &
                                             MOSE_End => Shared_Step_End
    use hydraMF_Mod_BC_Coupled_Fluxes, only: BC_Coupled_Fluxes
    use hydra_Mod_Timers,              only: timer_fuss_begin, timer_fuss_end, timer_fluid_begin, timer_fluid_end, &
                                             timer_coup_begin, timer_coup_end
    implicit none
    type(FUSS_simulation_type), intent(inout) :: FUSS_simulation
    type(MOSE_simulation_type), intent(inout) :: MOSE_simulation
    logical,                    intent(in)    :: coupled
    integer :: k

    call FUSS_Begin ( FUSS_simulation%domain )
    call MOSE_Begin ( MOSE_simulation%domain )

    do k = 1, MOSE_time_scheme%n_RK
      if ( coupled ) then
        call timer_coup_begin()
        call BC_Coupled_Fluxes ( FUSS_simulation%domain(1), MOSE_simulation%domain(1), 1 )
        call timer_coup_end()
      endif
      call timer_fuss_begin()
      call FUSS_Stage ( FUSS_simulation%domain, k, No_Source )
      call timer_fuss_end()
      call timer_fluid_begin()
      call MOSE_Stage ( MOSE_simulation%domain, k, No_Source )
      call timer_fluid_end()
    enddo

    call FUSS_End ( FUSS_simulation%domain )
    call MOSE_End ( MOSE_simulation%domain )

  end subroutine Advance_Stages


  subroutine No_Source ()
  end subroutine No_Source

end module hydraMF_Mod_Stages
