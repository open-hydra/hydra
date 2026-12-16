module hydraMI2_Config_Types_m
  use iso_fortran_env, only: R8 => real64

  implicit none
  private

  !> IGLOO's coupling per cycle ([HYDRA-Parameters] IGLOO-coupling): none, sources, euler
  integer, parameter, public :: IGLOO_NONE = 0, IGLOO_SOURCES = 1, IGLOO_EULER = 2

  !! ------------------------------------------------------
  !! MI2 coupling parameters ------------------------------
  !! ------------------------------------------------------
  type :: hydra_MI2_parameters_t
    ! [HYDRA-Parameters]
    integer,  allocatable, dimension(:) :: ICE_iter    ! ICE   iterations per coupling step, per cycle
    integer,  allocatable, dimension(:) :: IGLOO_coupling  ! IGLOO's coupling per cycle: IGLOO_NONE, _SOURCES, _EULER
    character(len=1024)                 :: IGLOO_coupling_str  ! IGLOO-coupling as input.ini gives it, one word per cycle
    logical                             :: relaxation  ! under-relax the IGLOO->MOSE source
    real(R8), allocatable, dimension(:) :: relCoeff    ! relaxation coefficient, one per cycle (1 when off)
    ! Raw relaxation-coeff read buffer: one value, or one per cycle
    real(R8), allocatable, dimension(:) :: relCoeff_raw
    ! [MI2-Coupling]
    logical :: report           = .false.   ! print, per coupling step, what the coupler hands the gas
    logical :: datum_correction = .true.    ! apply the enthalpy-datum offsets (false: diagnostic only)
    real(R8) :: shortage_limit  = 0.01_R8   ! the largest share of a consumed species a cell may lack before the run stops
    ! [HYDRA-IO]
    integer  :: sol_dcoupling   = 1000000000  ! coupling steps of the run between common outputs (cycles not shared)
    integer  :: sol_diter       = 1000000000  ! MOSE iterations between common outputs (shared steps)
    real(R8) :: sol_dtime       = 1.e30_R8    ! MOSE physical time between them
    logical  :: dcoupling_given = .false.     ! sol-dcoupling given
    logical  :: diter_given     = .false.     ! sol-diter or sol-dtime given
    ! DERIVED (set by Scan_Ini_MI2 from what input.ini carries)
    logical :: run_ICE   = .false.   ! true when ICE-iter   is present in input.ini
    logical :: run_IGLOO = .false.   ! true when IGLOO-coupling is present in input.ini
    integer :: n_relax_given = 0     ! how many relaxation-coeff values the file actually carried
    ! DERIVED after MOSE's set-up (Check_MOSE_Grid_Levels)
    logical :: coarse_start = .false.   ! MOSE starts on its coarse grids: a [MOSE-Multigrid] level<m>-iter > 0, m > 1
  end type hydra_MI2_parameters_t
  !! ------------------------------------------------------

  type(hydra_MI2_parameters_t), public :: hydra_MI2_obj

end module hydraMI2_Config_Types_m
