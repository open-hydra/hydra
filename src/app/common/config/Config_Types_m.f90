module hydra_Config_Types_m
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use hydra_Parameters_m

  implicit none
  private

  !! ------------------------------------------------------
  !! Simulation Parameters --------------------------------
  !! ------------------------------------------------------
  type :: hydra_simulation_parameters_t
    character(len=llen_) :: warning_message
    character(len=llen_) :: error_message
    character(len=llen_) :: description
    ! USER-DEFINED INPUTS
    integer,  allocatable, dimension(:) :: N_Coupling, FUSS_iter, MOSE_iter, ARES_iter
    logical   :: time_accurate
    real(R8)  :: time_threshold   ! Tempo max per arresto esecuzione 
    integer   :: iter_threshold   ! Numero max iterate per arresto esecuzione
  end type hydra_simulation_parameters_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Input-Output -----------------------------------------
  !! ------------------------------------------------------
  type :: hydra_io_t
    character(len=llen_) :: warning_message
    character(len=llen_) :: error_message
    character(len=llen_) :: description
    ! USER-DEFINED INPUTS
    integer              :: coupling_diter         ! couplingiteration interval to save the solution
    real(R8)             :: coupling_dtime         ! coupling time interval to save the solution
    logical              :: coupling_overwrite     ! switch to overwrite the solution
    character(len=llen_) :: coupling_format        ! solution format (native,tecplot,vtk) and formatting (ascii,raw)
    logical              :: coupling_wall
    integer              :: ini_diter              ! input.ini update
    integer              :: timer_diter            ! Coupling-step timing report (0 = off)
    ! Useful variables
    character(len=hlen_) :: Owallnames
    integer              :: Onwall
  end type hydra_io_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Coupled ablating wall --------------------------------
  !! ------------------------------------------------------
  !! hydra-MF: a FUSS face of type 307 coupled to a MOSE 103 face that blows the
  !! solid's pyrolysis gas. Unused without a 307 face.
  type :: hydra_ablation_t
    character(len=llen_) :: warning_message
    character(len=llen_) :: error_message
    character(len=llen_) :: description
    ! USER-DEFINED INPUTS
    character(len=llen_) :: wall_file        ! per-face h_r and q_rad of the 307 faces, INPUT/<file>
    character(len=llen_) :: edge_gas         ! edge-gas mass fractions in MOSE's species order ('none': one species)
    real(R8)             :: enthalpy_datum   ! h(FUSS B' tables) - h(MOSE thermo.dat) of the edge gas [J/kg]
    integer              :: report_diter     ! coupling-step report frequency (0 = off)
    character(len=llen_) :: energy_mismatch_max ! refuse above this |h_g(FUSS) - h_MOSE(pyrolysis-gas)| [J/kg] ('none')
    character(len=llen_) :: env_dump         ! OUTPUT/<file>: the exchange values of every FUSS step, per 307 face ('none')
    character(len=llen_) :: handover_dump    ! OUTPUT/<file>: per stage, the 307 faces' T_w and mdot handed over ('none')
    character(len=llen_) :: wall_pressure_file ! INPUT/<file>: a fixed p_w per 307 face handed FUSS ('none': MOSE's)
    character(len=llen_) :: coefficient_relaxation ! omega in (0, 1] of rho_e u_e C_H <- C_last + omega (C_MOSE - C_last)
                                                   ! (a string: a value that is not one number is refused, not defaulted)
    character(len=llen_) :: stage_iterations ! at most that many re-solves per stage of the 307 balances on the stage-by-
                                             ! stage path, a secant per face (a string: not one integer >= 0 is refused)
  end type hydra_ablation_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Multigrid --------------------------------------------
  !! ------------------------------------------------------
  type :: hydra_multigrid_t
    character(len=llen_) :: warning_message
    character(len=llen_) :: error_message
    character(len=llen_) :: description
    ! USER-DEFINED INPUTS
    integer              :: MGL                ! Number of multigrid levels
    integer, allocatable :: iter_threshold(:)  ! Number of iterations for each level
    ! Coupled FAS cycle of the two solvers (hydra-AF, hydra-MF)
    character(len=llen_) :: cycle = 'none'     ! none (grid sequencing only), v, w
    integer              :: pre_iter    = 2    ! smoothing steps on a coarse level before its coarse-grid visit
    integer              :: post_iter   = 0    ! smoothing steps on a coarse level after the correction
    integer              :: coarse_iter = 1    ! smoothing steps on the coarsest level of a cycle
    integer              :: cycle_start = 0    ! iteration of the running level from which the cycle acts
  end type hydra_multigrid_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  type(hydra_simulation_parameters_t), public :: hydra_obj_sim_param
  type(hydra_io_t), public                    :: hydra_obj_io
  type(hydra_multigrid_t), public             :: hydra_obj_multigrid
  type(hydra_ablation_t), public              :: hydra_obj_ablation
  !! ------------------------------------------------------
  !! ------------------------------------------------------
  
end module hydra_Config_Types_m